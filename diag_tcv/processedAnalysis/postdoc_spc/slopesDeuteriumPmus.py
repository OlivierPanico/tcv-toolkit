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

#Adding info on the 'quality' of the avalanche: 
# 0: very trustable, 1: medium confidence, 2: low
# Doing the same for the correlation length 

dfDoubleSlope_ampCorrel_postdocspc = pd.DataFrame(columns = ['shot', 'sweep', 'plateau', 'NB1','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval', 'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr', 'aval_quality', 'lc_quality', 'dn_dr_loc', 'dTe_dr_loc', 'dTi_dr_loc', 'dn_dr_n_loc', 'dTe_dr_T_loc', 'dTi_dr_T_loc'])

save_df = False



#%%
a=CorrelationAnalysis(81069, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_aval_excl = [2]
ind_turb_pos = [16,19]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb,exclude_aval=ind_aval_excl, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [4], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [9,15]
ind_aval = None#[3,10]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [4], 'plateau': [1], 'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [5], 'plateau': [0], 'NB1': [500],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [7,15]
ind_aval = [3,8]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [5], 'plateau': [1],  'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 
                        'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,19]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [6], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,15]
ind_aval = None#[0,9]
ind_turb_pos = None#[16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [6], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(7, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [7], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [7], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [2], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [8], 'plateau': [0], 'NB1': [167],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [7,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,19]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [8], 'plateau': [1],  'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    

# %%
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [9], 'plateau': [0], 'NB1': [167],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [8,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [9], 'plateau': [1],  'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

# %%
prepData = a.prepare_coherence_for_plot(10, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_excl_aval = [2,4]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval,exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [81069], 'sweep': [10], 'plateau': [0], 'NB1': [167],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81069],'sweep': [10], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    


# %%
# %%
a = CorrelationAnalysis(81084, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,7]
ind_excl_aval = [2]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [4], 'plateau': [0], 'NB1': [250],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [4], 'plateau': [1],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
#%%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [5], 'plateau': [0], 'NB1': [250],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [5], 'plateau': [1],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,14]
ind_aval = [0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [6], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [6], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(7, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [7], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,14]
ind_aval = None#[0,9]
ind_turb_pos = None#[16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [7], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [2], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [8], 'plateau': [0], 'NB1': [300],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [8], 'plateau': [1],  'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_exclude_aval = [2]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_exclude_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [9], 'plateau': [0], 'NB1': [300],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [8,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [9], 'plateau': [1],  'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

#%%
prepData = a.prepare_coherence_for_plot(10, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_excl_aval = [2]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81084], 'sweep': [10], 'plateau': [0], 'NB1': [300],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81084],'sweep': [10], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
a= CorrelationAnalysis(81065, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
# ind_turb = [8,15]
# ind_aval = None#[0,8]
# ind_turb_pos = [16,21]
# delta=prepData['plateau0']['delta']
# maxcorr=prepData['plateau0']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau0']['rho_s_loc']
# rho_loc = prepData['plateau0']['rho_loc']
# k_perp_ref = prepData['plateau0']['k_perp_ref']
# k_perp_hop = prepData['plateau0']['k_perp_hop
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

# new_row = pd.DataFrame({'shot': [81065], 'sweep': [4], 'plateau': [0], 'NB1': [260],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [4], 'plateau': [1],  'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [5], 'plateau': [0], 'NB1': [260],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [5], 'plateau': [1],  'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [6], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [6], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(7, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_excl_aval = [2,4,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [7], 'plateau': [0], 'NB1': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep7']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [7], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,16]
ind_aval = [0,8]
ind_turb_pos = [16,19]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [8], 'plateau': [0], 'NB1': [355],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep8']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [8], 'plateau': [1],  'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [9], 'plateau': [0], 'NB1': [355],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [10,15]
ind_aval = [3,11]
ind_turb_pos = [16,20]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep9']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [9], 'plateau': [1],  'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(10, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [81065], 'sweep': [10], 'plateau': [0], 'NB1': [355],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep10']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [81065],'sweep': [10], 'plateau': [1],  'NB1': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
a = CorrelationAnalysis(82607, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_excl_aval = [2]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82607], 'sweep': [3], 'plateau': [0], 'NB1': [250],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [3], 'plateau': [1],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [3], 'plateau': [2],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82607], 'sweep': [4], 'plateau': [0], 'NB1': [250],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [4], 'plateau': [1],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [4], 'plateau': [2],  'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%

prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_excl_aval = [2,4]
ind_turb_pos = [16,19]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82607], 'sweep': [5], 'plateau': [0], 'NB1': [140],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [5], 'plateau': [1],  'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82607], 'sweep': [6], 'plateau': [0], 'NB1': [140],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [2,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [6], 'plateau': [1],  'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82607],'sweep': [6], 'plateau': [2],  'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
a = CorrelationAnalysis(82615, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82615], 'sweep': [3], 'plateau': [0], 'NB1': [406],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [3], 'plateau': [1],  'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [4,15]#[9,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [3], 'plateau': [2],  'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [5,15]
ind_aval = [1,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82615], 'sweep': [4], 'plateau': [0], 'NB1': [406],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [4], 'plateau': [1],  'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [9,15]
ind_aval = [0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [4], 'plateau': [2],  'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [2], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [8,15]
ind_aval = [2,9]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82615], 'sweep': [5], 'plateau': [0], 'NB1': [330],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [5], 'plateau': [1],  'NB1': [330], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [6,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [5], 'plateau': [2],  'NB1': [330], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

# %%
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [1,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [82615], 'sweep': [6], 'plateau': [0], 'NB1': [330],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [6], 'plateau': [1],  'NB1': [330], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [82615],'sweep': [6], 'plateau': [2],  'NB1': [330], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
# %%
a = CorrelationAnalysis(88942, numDemod=False)
prepData = a.prepare_coherence_for_plot(2, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [1,15]
ind_aval = None# [1,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [88942], 'sweep': [2], 'plateau': [0], 'NB1': [510],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

ind_turb = [7,15]
ind_turb_excl = [3]
ind_aval = [0,8]
ind_turb_pos = [16,19]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [88942],'sweep': [2], 'plateau': [1],  'NB1': [510], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [8,15]
ind_turb_excl = None#[3]
ind_aval = [1,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [88942],'sweep': [2], 'plateau': [2],  'NB1': [510], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [9,15]
ind_turb_excl = None#[3]
ind_aval = [0,10]
ind_turb_pos = [16,19]
delta=prepData['plateau3']['delta']
maxcorr=prepData['plateau3']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau3']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
k_perp_ref = prepData['plateau3']['k_perp_ref']
k_perp_hop = prepData['plateau3']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][3], rho_loc)

new_row = pd.DataFrame({'shot': [88942],'sweep': [2], 'plateau': [3],  'NB1': [510], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)


#%%
a = CorrelationAnalysis(88943, numDemod=False)
prepData = a.prepare_coherence_for_plot(2, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [1,15]
ind_aval = None# [1,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [88943], 'sweep': [2], 'plateau': [0], 'NB1': [510],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

ind_turb = [7,15]
ind_turb_excl = [3,4]
ind_aval = [0,8]
ind_turb_pos = [16,19]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [88943],'sweep': [2], 'plateau': [1],  'NB1': [510], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [8,15]
ind_turb_excl = None#[3]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [88943],'sweep': [2], 'plateau': [2],  'NB1': [510], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [9,15]
ind_turb_excl = None#[3]
ind_aval = [0,10]
ind_turb_pos = [16,19]
delta=prepData['plateau3']['delta']
maxcorr=prepData['plateau3']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau3']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
k_perp_ref = prepData['plateau3']['k_perp_ref']
k_perp_hop = prepData['plateau3']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][3], rho_loc)

new_row = pd.DataFrame({'shot': [88943],'sweep': [2], 'plateau': [3],  'NB1': [510], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

#%%
a = CorrelationAnalysis(88944, numDemod=False)
prepData = a.prepare_coherence_for_plot(2, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,15]
ind_turb_excl = [2,3]
ind_aval = None# [1,8]
ind_turb_pos = [16,19]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [88944], 'sweep': [2], 'plateau': [0], 'NB1': [670],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

ind_turb = [6,15]
ind_turb_excl = [4,5]
ind_aval = [0,7]
ind_turb_pos = [16,19]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [88944],'sweep': [2], 'plateau': [1],  'NB1': [670], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [2], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [11,15]
ind_turb_excl = None#[3]
ind_aval = [0,12]
ind_turb_pos = [16,20]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [88944],'sweep': [2], 'plateau': [2],  'NB1': [670], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [10,15]
ind_turb_excl = None#[3]
ind_aval = [0,9]
ind_turb_pos = [16,19]
delta=prepData['plateau3']['delta']
maxcorr=prepData['plateau3']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau3']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
k_perp_ref = prepData['plateau3']['k_perp_ref']
k_perp_hop = prepData['plateau3']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][3], rho_loc)

new_row = pd.DataFrame({'shot': [88944],'sweep': [2], 'plateau': [3],  'NB1': [670], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

#%%
a = CorrelationAnalysis(88945, numDemod=False)
prepData = a.prepare_coherence_for_plot(2, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [1,12]
ind_turb_excl = [5,6]
ind_aval = None# [1,8]
ind_turb_pos = [11,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [88945], 'sweep': [2], 'plateau': [0], 'NB1': [685],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

ind_turb = [4,12]
ind_turb_excl = [2,3]
ind_aval = [0,4]
ind_turb_pos = [11,17]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [88945],'sweep': [2], 'plateau': [1],  'NB1': [685], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [3,12]
ind_turb_excl = None#[3]
ind_aval = [0,4]
ind_turb_pos = [11,18]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [88945],'sweep': [2], 'plateau': [2],  'NB1': [685], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [6,11]
ind_turb_excl = None#[3]
ind_aval = None#[0,9]
ind_turb_pos = [11,19]
delta=prepData['plateau3']['delta']
maxcorr=prepData['plateau3']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau3']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
k_perp_ref = prepData['plateau3']['k_perp_ref']
k_perp_hop = prepData['plateau3']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][3], rho_loc)

new_row = pd.DataFrame({'shot': [88945],'sweep': [2], 'plateau': [3],  'NB1': [685], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [2], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
    
#%%
a = CorrelationAnalysis(88946, numDemod=False)
prepData = a.prepare_coherence_for_plot(2, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [5,12]
ind_turb_excl = [1,6]
ind_aval = None# [1,8]
ind_turb_pos = [11,17]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [88946], 'sweep': [2], 'plateau': [0], 'NB1': [685],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

ind_turb = [5,12]
ind_turb_excl = [1,2]
ind_aval = [0,6]
ind_turb_pos = [11,18]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [88946],'sweep': [2], 'plateau': [1],  'NB1': [685], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [5,11]
ind_turb_excl = None#[3]
ind_aval = [2,6]
ind_turb_pos = [11,17]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [88946],'sweep': [2], 'plateau': [2],  'NB1': [685], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [6,11]
ind_turb_excl = None#[3]
ind_aval = [0,7]
ind_turb_pos = [12,17]
delta=prepData['plateau3']['delta']
maxcorr=prepData['plateau3']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau3']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
k_perp_ref = prepData['plateau3']['k_perp_ref']
k_perp_hop = prepData['plateau3']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][3], rho_loc)

new_row = pd.DataFrame({'shot': [88946],'sweep': [2], 'plateau': [3],  'NB1': [685], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

#%%
a = CorrelationAnalysis(88947, numDemod=False)
prepData = a.prepare_coherence_for_plot(2, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = None#[5,12]
ind_turb_excl = None#[1,6]
ind_aval = None# [1,8]
ind_turb_pos = [11,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': [88947], 'sweep': [2], 'plateau': [0], 'NB1': [670],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)

ind_turb = [8,11]
ind_turb_excl = None#[1,2]
ind_aval = [0,6]
ind_turb_pos = [11,15]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': [88947],'sweep': [2], 'plateau': [1],  'NB1': [670], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [5,11]
ind_turb_excl = None#[3]
ind_aval = [0,6]
ind_turb_pos = [11,16]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': [88947],'sweep': [2], 'plateau': [2],  'NB1': [670], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)



ind_turb = [8,12]
ind_turb_excl = None#[3]
ind_aval = [0,7]
ind_turb_pos = [12,16]
delta=prepData['plateau3']['delta']
maxcorr=prepData['plateau3']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau3']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
k_perp_ref = prepData['plateau3']['k_perp_ref']
k_perp_hop = prepData['plateau3']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, exclude_turb=ind_turb_excl)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep2']['plateau_time_windows'][3], rho_loc)

new_row = pd.DataFrame({'shot': [88947],'sweep': [2], 'plateau': [3],  'NB1': [670], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop]})

if save_df:
    dfDoubleSlope_ampCorrel_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_postdocspc, new_row], ignore_index=True)
    
# %%
############# ##########
#### =========== ##########
############# ##########
if save_df:
    data_path='/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
    dfDoubleSlope_ampCorrel_postdocspc.to_csv(data_path + 'PmusCorrelationLengthDeuteriumPostdocspc_nws16.csv')
    dfDoubleSlope_ampCorrel_postdocspc.to_pickle(data_path + 'PmusCorrelationLengthDeuteriumPostdocspc_nws16.pkl')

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
dfDoubleSlope_ampCorrel_ech_postdocspc = pd.DataFrame(columns = ['shot', 'sweep', 'plateau', 'ECH','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval', 'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr', 'aval_quality', 'lc_quality', 'dn_dr_loc', 'dTe_dr_loc', 'dTi_dr_loc', 'dn_dr_n_loc', 'dTe_dr_T_loc', 'dTi_dr_T_loc', 'k_perp_ref', 'k_perp_hop'])

save_df = True


#%%
a=CorrelationAnalysis(82611, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_excl_aval = [4]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval= ind_excl_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 3, 'plateau': 0, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,8]
ind_excl_aval = [2]
ind_turb_pos = [16,21]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 3, 'plateau': 1, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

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
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [7,15]
ind_aval = [1,8]
ind_excl_aval = [2]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 4, 'plateau': 0, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = None#[1,7]
ind_turb_pos = [16,20]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 4, 'plateau': 1, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    
ind_turb = [7,13]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 4, 'plateau': 2, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [4,14]
ind_aval = [0,5]
ind_turb_pos = [16,19]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 5, 'plateau': 0, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [8,15]
ind_aval = [0,9]
ind_excl_aval = [1]
ind_turb_pos = [16,21]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 5, 'plateau': 1, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = [8,15]
ind_aval = [0,4]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][2], rho_loc)

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 5, 'plateau': 2, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', load_from_pascale=True, retdata=True)
#%%
ind_turb = [2,13]
ind_aval = None #[0,8]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 6, 'plateau': 0, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [16,21]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 6, 'plateau': 1, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = [3,14]
ind_aval = [0,4]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][2], rho_loc)

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82611, 'sweep': 6, 'plateau': 2, 'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
a=CorrelationAnalysis(82612, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [1,7]
ind_excl_aval = [1]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 3, 'plateau': 0, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 3, 'plateau': 1, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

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
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep3']['plateau_time_windows'][2], rho_loc)

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 3, 'plateau': 2, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%

prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', load_from_pascale=True, retdata=True)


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
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 4, 'plateau': 0, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [0], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [8,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
exclude_aval = None#[1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 4, 'plateau': 1, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [1],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = [3,15]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 4, 'plateau': 2, 'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%

prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [8,14]
ind_aval = [0,9]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 5, 'plateau': 0, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [1],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [7,15]
ind_aval = [0,7]
ind_excl_aval = [2]
ind_turb_pos = [16,20]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=ind_excl_aval, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 5, 'plateau': 1, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
    

ind_turb = [8,15]
ind_aval = None#[3,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][2], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 5, 'plateau': 2, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [0,13]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][0], rho_loc)

new_row = pd.DataFrame({'shot': 82612, 'sweep': 6, 'plateau': 0, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [6,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
exclude_aval = [1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][1], rho_loc)


new_row = pd.DataFrame({'shot': 82612, 'sweep': 6, 'plateau': 1, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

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
k_perp_ref = prepData['plateau2']['k_perp_ref']
k_perp_hop = prepData['plateau2']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep6']['plateau_time_windows'][2], rho_loc)


new_row = pd.DataFrame({'shot': 82612, 'sweep': 6, 'plateau': 2, 'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
a=CorrelationAnalysis(81087, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,19]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][0], rho_loc)


new_row = pd.DataFrame({'shot': 81087, 'sweep': 4, 'plateau': 0, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)


ind_turb = [8,12]
ind_aval = [0,9]
ind_turb_pos = [16,19]
exclude_aval = None#[1]

delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep4']['plateau_time_windows'][1], rho_loc)

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 81087, 'sweep': 4, 'plateau': 1, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [1], 'lc_quality': [2],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
    
# %%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', load_from_pascale=True, retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,8]
ind_excl_aval = [1,3]
ind_turb_pos = [16,21]

delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
k_perp_ref = prepData['plateau0']['k_perp_ref']
k_perp_hop = prepData['plateau0']['k_perp_hop']

dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][0], rho_loc)

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_excl_aval, ind_turb_pos=ind_turb_pos, impose_max=False,caption=True, retdata=True)

new_row = pd.DataFrame({'shot': 81087, 'sweep': 5, 'plateau': 0, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [0],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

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
k_perp_ref = prepData['plateau1']['k_perp_ref']
k_perp_hop = prepData['plateau1']['k_perp_hop']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, impose_max=False,caption=True, retdata=True)


dn_dr_loc, dTe_dr_loc, dTi_dr_loc, dn_dr_n_loc, dTe_dr_T_loc, dTi_dr_T_loc = a.get_gradient_at_rho(a.processedData['sweep5']['plateau_time_windows'][1], rho_loc)

new_row = pd.DataFrame({'shot': 81087, 'sweep': 5, 'plateau': 1, 'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'aval_quality': [2], 'lc_quality': [2],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus], 'k_perp_ref': [k_perp_ref], 'k_perp_hop': [k_perp_hop],
                        'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df is True:
    dfDoubleSlope_ampCorrel_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_ech_postdocspc, new_row], ignore_index=True)
# %%
# %%
############# ##########
#### =========== ##########
############# ##########
if save_df:
    data_path='/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
    dfDoubleSlope_ampCorrel_ech_postdocspc.to_csv(data_path + 'PmuscorrelationLengthDeuteriumPostdocspcECH_nws16.csv')
    dfDoubleSlope_ampCorrel_ech_postdocspc.to_pickle(data_path + 'PmuscorrelationLengthDeuteriumPostdocspcECH_nws16.pkl')


# %%
