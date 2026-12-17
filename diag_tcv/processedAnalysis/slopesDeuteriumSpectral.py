#%%
from DBS.beamtracing.DBSbeam import _DBSbeam
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis, plot_correlation_slopes
import diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions as cF
import numpy as np 
import matplotlib.pyplot as plt
import scipy
from dataAnalysis.utils.plot_utils import plot_1d, my_text, my_legend

'''
Objective:
 - Compute first and second slopes of Deuterium discharges at different NBI powers
'''
import pandas as pd


#%%
dfDoubleSlope = pd.DataFrame(columns = ['NB1','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval',
           'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])

save_df = False

#%%
a=CorrelationAnalysis(81069, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [7,16]
ind_aval = [0,6]
ind_turb_pos = [15,20]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)


ind_turb = [8,16]
ind_aval = None
ind_turb_pos = [15,20]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%

a=CorrelationAnalysis(81069, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [2,16]
ind_aval = None
ind_turb_pos = [15,20]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

#%%

a=CorrelationAnalysis(81069, numDemod=True)
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [7,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%

a=CorrelationAnalysis(81069, numDemod=True)
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [1,7]
exclude_aval = [1]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [8,16]
ind_aval = [3,9]
ind_turb_pos = [15,20]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%
a=CorrelationAnalysis(82607, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [0,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)
ax.set_ylim(0.01,1.1)
new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

#%%
a=CorrelationAnalysis(82607, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [0,9]
exclude_aval = [1]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval = exclude_aval, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,16]
ind_aval = None#[0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [0,16]
ind_aval = None#[1,7]
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)


#%%
a=CorrelationAnalysis(82607, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [9,16]
ind_aval = [0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [7,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [4,16]
ind_aval = None#[1,7]
ind_turb_pos = None# [15,20]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%
a=CorrelationAnalysis(82607, numDemod=True)
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [9,16]
ind_aval = [3,9]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [3,16]
ind_aval = None#[1,7]
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

#%%
a=CorrelationAnalysis(82615, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
ind_turb = [7,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,16]
ind_aval = [0,6] 
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']], 'dn_dr_loc': [dn_dr_loc], 'dTe_dr_loc': [dTe_dr_loc], 'dTi_dr_loc': [dTi_dr_loc], 'dn_dr_n_loc': [dn_dr_n_loc], 'dTe_dr_T_loc': [dTe_dr_T_loc], 'dTi_dr_T_loc': [dTi_dr_T_loc]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [10,16]
ind_aval = [1,7]
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%
a=CorrelationAnalysis(82615, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [7,16]
ind_aval = [0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [3,16]
ind_aval = None#[0,6] 
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

#%%
a=CorrelationAnalysis(82615, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [7,16]
ind_aval = [0,8]
exclude_aval = [1]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [6,16]
ind_aval = None#[0,6] 
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

#%%
a=CorrelationAnalysis(82615, numDemod=True)
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)
ind_turb = [7,16]
ind_aval = [0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [5,16]
ind_aval = [1,6] 
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)


''' rajouter rho_loc + renvoyer les valeurs des pentes + mettre rho_s en mm 
il faudrait automatiquement enregistrer les valeurs des pentes avec rho, rho_s, le plateau de puissance dans un fichier txt
'''

#%%

a=CorrelationAnalysis(81065, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [2,16]
ind_aval = None
ind_turb_pos = [15,20]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)


#%%

a=CorrelationAnalysis(81065, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [2,16]
ind_aval = None
ind_turb_pos = [15,20]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%

a=CorrelationAnalysis(81065, numDemod=True)
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [2,16]
ind_aval = None
ind_turb_pos = [15,20]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%

a=CorrelationAnalysis(81065, numDemod=True)
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)



# %%

### ============================================================================= ###
### ======================== ECRH PLASMAS ======================================= ###
### ============================================================================= ###

dfDoubleSlope_ecrh = pd.DataFrame(columns = ['ECH','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval',
           'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr', 'rho_hop_err_plus', 'rho_hop_err_minus'])
save_df = False
#%%

a=CorrelationAnalysis(82611, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
ind_turb = [7,16]
ind_aval = [0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})
if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)


ind_turb = [6,16]
ind_aval = [0,7]
exclude_aval = [2,5]
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})
if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
#%%
a=CorrelationAnalysis(82611, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [4,9]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

ax.set_ylim(0.02,1.1)
if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [8,16]
ind_aval = [0,8]
exclude_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

#%%
a=CorrelationAnalysis(82611, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [0,16]
ind_aval = None#[0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,16]
ind_aval = None#[0,7]
exclude_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
#%%
a=CorrelationAnalysis(82611, numDemod=True)
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)
ind_turb = [0,16]
ind_aval = None#[0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [8,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,16]
ind_aval = None#[0,7]
exclude_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

# %%
a=CorrelationAnalysis(82612, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = None#[0,5]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [8,16]
ind_aval = None#[0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,16]
ind_aval = None#[0,7]
exclude_aval = [1,2,3]
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
#%%
a=CorrelationAnalysis(82612, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [0,6]
exclude_aval = [4]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [4,16]
ind_aval = None#[0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,16]
ind_aval = None#[0,8]
exclude_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
#%%
a=CorrelationAnalysis(82612, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [4,16]
ind_aval = [0,4]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [6,16]
ind_aval = [0,7]
exclude_aval = [2]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,16]
ind_aval = [0,8]
exclude_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
    
#%%
a=CorrelationAnalysis(82612, numDemod=True)
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)
ind_turb = [0,16]
ind_aval = None#[0,8] 
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [6,16]
ind_aval = [0,7]
exclude_aval = [1]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,16]
ind_aval = [0,8]
exclude_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
    



#%%
a=CorrelationAnalysis(81087, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [0,8]
exclude_aval= [2]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [6,16]
ind_aval = [0,7]
exclude_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    

#%%
a=CorrelationAnalysis(81087, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [5,16]
ind_aval = [0,6]
exclude_aval= [1]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [6,16]
ind_aval = None#[0,7]
exclude_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
    

# %%
dfDoubleSlope_ecrh.to_csv('correlationLengthDeuteriumEcrh.csv')


#%% 
