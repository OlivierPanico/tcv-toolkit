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


save_df = True

#%%
a=CorrelationAnalysis(81069, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)


ind_turb = [9, 15]
ind_aval = None
ind_turb_pos = [16,20]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%

a=CorrelationAnalysis(81069, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [3,15]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

#%%

a=CorrelationAnalysis(81069, numDemod=True)
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,6]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [9,15]
ind_aval = [3,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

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
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [8,16]
ind_aval = [3,9]
ind_turb_pos = [15,20]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [167], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%
a=CorrelationAnalysis(82607, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,16]
ind_aval = None#[0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [3,15]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)
ax.set_ylim(0.01,1.1)
new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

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
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval = exclude_aval, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,16]
ind_aval = None#[0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [4,15]
ind_aval = None#[1,7]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [250], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)


#%%
a=CorrelationAnalysis(82607, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [9,16]
ind_aval = [0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [5,14]
ind_aval = None#[0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = None#[4,16]
ind_aval = None#[1,7]
ind_turb_pos = None# [15,20]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%
a=CorrelationAnalysis(82607, numDemod=True)
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [4,14]
ind_aval = None#[3,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [4,15]
ind_aval = None#[1,7]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [140], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

#%%
a=CorrelationAnalysis(82615, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
ind_turb = [7,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [7,14]
ind_aval = None#[0,6] 
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [7,15]
ind_aval = None#[1,10]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)
ax.set_ylim(0.01, 1.1)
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
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [4,15]
ind_aval = None#[0,6] 
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [406], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,15]
ind_aval = None#[0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)
ax.set_ylim(0.01, 1.1)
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
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [5,14]
ind_aval = None#[0,6] 
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [5,15]
ind_aval = None#[0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)
ax.set_ylim(0.01, 1.1)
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
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [5,15]
ind_aval = None#[1,6] 
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
ind_turb = [6,15]
ind_aval = [2,7]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'NB1': [300], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)


#%%

a=CorrelationAnalysis(81065, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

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
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)
#%%

a=CorrelationAnalysis(81065, numDemod=True)
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)
ind_turb = [6,16]
ind_aval = [0,7]
ind_turb_pos = [15,20]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [10,16]
ind_aval = [4, 12]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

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
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

ind_turb = [10,16]
ind_aval = [4,11]
ind_turb_pos = [15,20]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'NB1': [355], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope = pd.concat([dfDoubleSlope, new_row], ignore_index=True)

#%%
if save_df:
    dfDoubleSlope.to_csv('correlationLengthDeuteriumNbiTime.csv')


# %%

### ============================================================================= ###
### ======================== ECRH PLASMAS ======================================= ###
### ============================================================================= ###

dfDoubleSlope_ecrh = pd.DataFrame(columns = ['ECH','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval',
           'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr', 'rho_hop_err_plus', 'rho_hop_err_minus'])
save_df = True
#%%

a=CorrelationAnalysis(82611, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [4,9]
exclude_aval=[1]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']

ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [5,16]
ind_aval = [0,6]
exclude_aval=[1]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})
if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)


ind_turb = None#[6,14]
ind_aval = None#[0,7]
exclude_aval = None#[2,5]
ind_turb_pos = None#[16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})
if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
#%%
a=CorrelationAnalysis(82611, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [4,8]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

ax.set_ylim(0.02,1.1)
if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
ind_turb = [6,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = None#[8,14]
ind_aval = None#[0,8]
exclude_aval = None
ind_turb_pos = None#[16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

#%%
a=CorrelationAnalysis(82611, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [9,16]
ind_aval = [0,9]
exclude_aval = [1]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = None#[7,16]
ind_aval = None#[0,7]
exclude_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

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
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [8,16]
ind_aval = [0,8]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = None#[7,16]
ind_aval = None#[0,7]
exclude_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'ECH': [810], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

# %%
a=CorrelationAnalysis(82612, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)
ind_turb = [4,14]
ind_aval = None#[0,5]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [5,16]
ind_aval = [0,6]
exclude_aval = [1]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = None#[7,16]
ind_aval = None#[0,7]
exclude_aval = None#[1,2,3]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
#%%
a=CorrelationAnalysis(82612, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [5,14]
ind_aval = [1,6]
exclude_aval = None#[4]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [5,16]
ind_aval = [0,6]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = None#[7,16]
ind_aval = None#[0,8]
exclude_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [890], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
#%%
a=CorrelationAnalysis(82612, numDemod=True)
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)
ind_turb = [5,14]
ind_aval = [1,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,16]
ind_aval = [0,7]
exclude_aval = None#[2]
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [8,13]
ind_aval = None#[0,8]
exclude_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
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
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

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
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,14]
ind_aval = None#[0,8]
exclude_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcoh=prepData['plateau2']['maxcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
rho_hop_err_plus = prepData['plateau2']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau2']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
new_row = pd.DataFrame({'ECH': [1180], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
    



#%%
a=CorrelationAnalysis(81087, numDemod=True)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
ind_turb = [8,16]
ind_aval = [0,9]
exclude_aval= None#[2]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = None#[6,16]
ind_aval = [0,9]
exclude_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)
ax.set_ylim(0.01, 1.1)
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
exclude_aval= None#[1]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcoh=prepData['plateau0']['maxcoh']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
rho_hop_err_plus = prepData['plateau0']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau0']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)

ind_turb = [7,14]
ind_aval = [0,8]
exclude_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcoh=prepData['plateau1']['maxcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
rho_hop_err_plus = prepData['plateau1']['rho_hop_err_plus']
rho_hop_err_minus = prepData['plateau1']['rho_hop_err_minus']
ax,data = plot_correlation_slopes(delta, maxcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=exclude_aval, retdata=True)

new_row = pd.DataFrame({'ECH': [590], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']],
                        'rho_hop_err_plus': [rho_hop_err_plus], 'rho_hop_err_minus': [rho_hop_err_minus]})

if save_df is True:
    dfDoubleSlope_ecrh = pd.concat([dfDoubleSlope_ecrh, new_row], ignore_index=True)
    
    

# %%
if save_df is True:
    dfDoubleSlope_ecrh.to_csv('correlationLengthDeuteriumEcrhTime.csv')
# %%
