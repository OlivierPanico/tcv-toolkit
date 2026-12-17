#%% imports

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
 - Compute first and second slopes of Deuterium discharges at different NB1 powers
'''

#%% 
dfDoubleSlope_ampCorrel_postdocspc = pd.DataFrame(columns = ['shot', 'sweep', 'plateau', 'NB1','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval', 'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])

save_df = False


#%%
a=CorrelationAnalysis(88944, numDemod=False)
prepData = a.prepare_coherence_for_plot(2, x_norm='rho_s', retdata=True)

#%%
ind_turb = None#[1,10]
ind_aval = None#[0,9]
ind_turb_pos = None#[11,18]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)



# dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

# new_row = pd.DataFrame({'shot': [81069],'sweep': [4], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

# if save_df:
#     dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)


ind_turb = None#[6,10]
ind_aval = None#[0,8]
ind_turb_pos = None#[12,15]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)


# dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

# new_row = pd.DataFrame({'shot': [81069],'sweep': [4], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

# if save_df:
#     dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)


ind_turb = None#[8,15]
ind_aval = None#[0,9]
ind_turb_pos = None#[16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)


# dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

# new_row = pd.DataFrame({'shot': [81069],'sweep': [4], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

# if save_df:
#     dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)


ind_turb = None#[8,15]
ind_aval = None#[0,9]
ind_turb_pos = None#[16,21]
delta=prepData['plateau3']['delta']
maxcorr=prepData['plateau3']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau3']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)


# dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

# new_row = pd.DataFrame({'shot': [81069],'sweep': [4], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

# if save_df:
#     dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)


ind_turb = None#[8,15]
ind_aval = None#[0,9]
ind_turb_pos = None#[16,21]
delta=prepData['plateau4']['delta']
maxcorr=prepData['plateau4']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau4']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau4']['rho_s_loc']
rho_loc = prepData['plateau4']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)


# dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

# new_row = pd.DataFrame({'shot': [81069],'sweep': [4], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

# if save_df:
#     dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    



#%%
a=CorrelationAnalysis(81069, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [4], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [9,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [4], 'plateau': [1], 'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [5], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [5], 'plateau': [1],  'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [6], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [6], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(7, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [7], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [5,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [7], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [8], 'plateau': [0], 'NB1': [167],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [7,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [8], 'plateau': [1],  'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    

# %%
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [9], 'plateau': [0], 'NB1': [167],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [8,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [9], 'plateau': [1],  'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

# %%
prepData = a.prepare_coherence_for_plot(10, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [10], 'plateau': [0], 'NB1': [167],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][0], rho_loc)

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [8,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [10], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    


# %%
# %%
a = CorrelationAnalysis(81084, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = None#[0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [4], 'plateau': [0], 'NB1': [250],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [4], 'plateau': [1],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
#%%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [5], 'plateau': [0], 'NB1': [250],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [5], 'plateau': [1],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [6], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = None#[16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [6], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(7, x_norm='rho_s', retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [7], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [7], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [8], 'plateau': [0], 'NB1': [300],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [8], 'plateau': [1],  'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [9], 'plateau': [0], 'NB1': [300],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [9], 'plateau': [1],  'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

#%%
prepData = a.prepare_coherence_for_plot(10, x_norm='rho_s', retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [10], 'plateau': [0], 'NB1': [300],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [10], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
a= CorrelationAnalysis(81065, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)

#%%
# ind_turb = [8,15]
# ind_aval = None#[0,8]
# ind_turb_pos = [16,21]
# delta=prepData['plateau0']['delta']
# maxcorr=prepData['plateau0']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau0']['rho_s_loc']
# rho_loc = prepData['plateau0']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

# new_row = pd.DataFrame({'shot': [81065], 'sweep': [4], 'plateau': [0], 'NB1': [260],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

# if save_df:
#     dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [4], 'plateau': [1],  'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [5], 'plateau': [0], 'NB1': [260],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [5], 'plateau': [1],  'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [6], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [6], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(7, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [7], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [7], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [8], 'plateau': [0], 'NB1': [355],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [8], 'plateau': [1],  'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [9], 'plateau': [0], 'NB1': [355],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [9], 'plateau': [1],  'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(10, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [10], 'plateau': [0], 'NB1': [355],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [7,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [10], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
a = CorrelationAnalysis(82607, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82607], 'sweep': [3], 'plateau': [0], 'NB1': [250],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [3], 'plateau': [1],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [1,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [3], 'plateau': [2],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82607], 'sweep': [4], 'plateau': [0], 'NB1': [250],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [4], 'plateau': [1],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [1,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [4], 'plateau': [2],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%

prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82607], 'sweep': [5], 'plateau': [0], 'NB1': [140],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [2,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [5], 'plateau': [1],  'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# ind_turb = [1,15]
# ind_aval = None#[0,9]
# ind_turb_pos = [16,21]
# delta=prepData['plateau2']['delta']
# maxcorr=prepData['plateau2']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau2']['rho_s_loc']
# rho_loc = prepData['plateau2']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][2], rho_loc)

# new_row = pd.DataFrame({'shot': [82607],'sweep': [5], 'plateau': [2],  'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

# if save_df:
#     dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82607], 'sweep': [6], 'plateau': [0], 'NB1': [140],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [2,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [6], 'plateau': [1],  'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [6], 'plateau': [2],  'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
a = CorrelationAnalysis(82615, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
#%%
ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82615], 'sweep': [3], 'plateau': [0], 'NB1': [406],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [3], 'plateau': [1],  'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [3], 'plateau': [2],  'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
#%%
ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82615], 'sweep': [4], 'plateau': [0], 'NB1': [406],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [4], 'plateau': [1],  'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [5,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [4], 'plateau': [2],  'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
#%%
ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82615], 'sweep': [4], 'plateau': [0], 'NB1': [330],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [5], 'plateau': [1],  'NB1': [330], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [9,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [5], 'plateau': [2],  'NB1': [330], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

# %%
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82615], 'sweep': [6], 'plateau': [0], 'NB1': [330],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [6], 'plateau': [1],  'NB1': [330], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

#%%  
ind_turb = [5,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [6], 'plateau': [2],  'NB1': [330], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
# %%
############# ##########
#### =========== ##########
############# ##########
if save_df:
    data_path='/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
    dfDoubleSlope_ampCorrel_postdocspc.to_csv(data_path + 'AmpCorrelationLengthDeuteriumPostdocspc.csv')


# %%
#########################################################################
#########################################################################
#########################################################################
#########################################################################
############################  ECH CASES  ################################
#########################################################################
#########################################################################
#########################################################################

#%%
dfDoubleSlope_ampCorrel_ech_postdocspc = pd.DataFrame(columns = ['shot', 'sweep', 'plateau', 'ECH','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval', 'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])

save_df = True


#%%
a=CorrelationAnalysis(82611, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)



new_row = pd.DataFrame({'shot': 82611, 'sweep': 3, 'plateau': 0, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 3, 'plateau': 1, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

# ind_turb = [4,15]
# ind_aval = None
# ind_turb_pos = [16,21]
# delta=prepData['plateau2']['delta']
# fit_maxspectralcoh=prepData['plateau2']['maxcorr']
# rho_s = prepData['plateau2']['rho_s_loc']
# rho_loc = prepData['plateau2']['rho_loc']
# rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
# rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']

# ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

# new_row = pd.DataFrame({'shot': 82611, 'sweep': 3, 'plateau': 2, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
#                         'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

# if save_df is True:
#     dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)

# %%
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [1,8]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 4, 'plateau': 0, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 4, 'plateau': 1, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    
ind_turb = None#[4,15]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 4, 'plateau': 2, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
#%%
ind_turb = [4,14]
ind_aval = None #[0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 5, 'plateau': 0, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [8,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 5, 'plateau': 1, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = None #[5,14]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 5, 'plateau': 2, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)
#%%
ind_turb = [4,14]
ind_aval = None #[0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 6, 'plateau': 0, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [8,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 6, 'plateau': 1, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = None #[5,14]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 6, 'plateau': 2, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
a=CorrelationAnalysis(82612, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 3, 'plateau': 0, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
exclude_aval = [1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 3, 'plateau': 1, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = [4,15]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 3, 'plateau': 2, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%

prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)

#%%
ind_turb = [5,14]
ind_aval = [0,6]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 4, 'plateau': 0, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
exclude_aval = None#[1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 4, 'plateau': 1, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = [3,13]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 4, 'plateau': 2, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%

prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)

#%%
ind_turb = [5,14]
ind_aval = [0,6]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 5, 'plateau': 0, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
exclude_aval = None#[1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 5, 'plateau': 1, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = [4,13]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 5, 'plateau': 2, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)

#%%
ind_turb = [0,14]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 6, 'plateau': 0, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
exclude_aval = None#[1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 6, 'plateau': 1, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = [3,14]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 6, 'plateau': 2, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
a=CorrelationAnalysis(81087, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 81087, 'sweep': 4, 'plateau': 0, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [8,12]
ind_aval = [0,9]
ind_turb_pos = [16,21]
exclude_aval = None#[1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 81087, 'sweep': 4, 'plateau': 1, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 81087, 'sweep': 5, 'plateau': 0, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,13]
ind_aval = [0,8]
ind_turb_pos = [16,21]
exclude_aval = None#[1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 81087, 'sweep': 5, 'plateau': 1, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
# %%
############# ##########
#### =========== ##########
############# ##########
if save_df:
    data_path='/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
    dfDoubleSlope_ampCorrel_ech_postdocspc.to_csv(data_path + 'AmpcorrelationLengthDeuteriumPostdocspcECH.csv')


# %%
