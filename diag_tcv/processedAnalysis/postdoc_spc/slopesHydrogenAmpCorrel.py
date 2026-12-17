#%% imports

from DBS.beamtracing.DBSbeam import _DBSbeam
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis, plot_correlation_slopes
import diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions as cF
import numpy as np 
import matplotlib.pyplot as plt
import scipy
from dataAnalysis.utils.plot_utils import plot_1d, my_text, my_legend
import pandas as pd

#%%
dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.DataFrame(columns = ['shot', 'sweep', 'plateau', 'NB1', 'NB2','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval', 'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])

save_df = True


#%% 
a = CorrelationAnalysis(80940, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)
#%%
a.plot_heating_with_sweeps([3,4,5,6,7,8,9,10])

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940], 'sweep': [4], 'plateau': [0], 'NB1': [600],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940],'sweep': [4], 'plateau': [1],  'NB1': [600],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    

#%%

prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)

#%%
ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940], 'sweep': [5], 'plateau': [0], 'NB1': [600],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [8,15]
ind_aval = [3,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940],'sweep': [5], 'plateau': [1],  'NB1': [600],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)


#%%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)

#%%
ind_turb = [6,15]
ind_aval = [0,7]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940], 'sweep': [6], 'plateau': [0], 'NB1': [0],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,14]
ind_aval = None#[3,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940],'sweep': [6], 'plateau': [1],  'NB1': [0],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)


#%%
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

new_row = pd.DataFrame({'shot': [80940], 'sweep': [7], 'plateau': [0], 'NB1': [0],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,14]
ind_aval = None#[3,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940],'sweep': [7], 'plateau': [1],  'NB1': [0],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)




#%% 


prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)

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

new_row = pd.DataFrame({'shot': [80940], 'sweep': [8], 'plateau': [0], 'NB1': [330],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [9,14]
ind_aval = [3,10]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940],'sweep': [8], 'plateau': [1],  'NB1': [330],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    

#%%
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', retdata=True)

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

new_row = pd.DataFrame({'shot': [80940], 'sweep': [9], 'plateau': [0], 'NB1': [330],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [9,14]
ind_aval = None#[3,10]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80940],'sweep': [9], 'plateau': [1],  'NB1': [330],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
       
   
    
#%%
prepData = a.prepare_coherence_for_plot(10, x_norm='rho_s', retdata=True)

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

new_row = pd.DataFrame({'shot': [80940], 'sweep': [9], 'plateau': [0], 'NB1': [330],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
    
# ind_turb = [9,14]
# ind_aval = None#[3,10]
# ind_turb_pos = [16,21]
# delta=prepData['plateau1']['delta']
# maxcorr=prepData['plateau1']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau1']['rho_s_loc']
# rho_loc = prepData['plateau1']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [80940],'sweep': [9], 'plateau': [1],  'NB1': [330],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



#%%
a = CorrelationAnalysis(80949, numDemod=False)
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)


#%%
'''
Power not stable for the first plateau
'''

# ind_turb = [8,15]
# ind_aval = [0,9]
# ind_turb_pos = [15,21]
# delta=prepData['plateau0']['delta']
# maxcorr=prepData['plateau0']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau0']['rho_s_loc']
# rho_loc = prepData['plateau0']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [80949], 'sweep': [4], 'plateau': [0], 'NB1': [840],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [3,16]
ind_aval = None#[0,9]
ind_turb_pos = [17,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949],'sweep': [4], 'plateau': [1],  'NB1': [840], 'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)


#%%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)


#%%


ind_turb = [8,15]
ind_aval = [0,9]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949], 'sweep': [5], 'plateau': [0], 'NB1': [840],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [8,15]
ind_aval = None#[0,9]
ind_turb_pos = [17,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949],'sweep': [5], 'plateau': [1],  'NB1': [840],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)


#%%

prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)


#%%


ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949], 'sweep': [6], 'plateau': [0], 'NB1': [840],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [9,14]
ind_aval = None#[0,9]
ind_turb_pos = [17,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949],'sweep': [6], 'plateau': [1],  'NB1': [840],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

#%%
prepData = a.prepare_coherence_for_plot(7, x_norm='rho_s', retdata=True)


#%%
''' Change of power during the first plateau '''

# ind_turb = [5,15]
# ind_aval = [0,6]
# ind_turb_pos = [15,21]
# delta=prepData['plateau0']['delta']
# maxcorr=prepData['plateau0']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau0']['rho_s_loc']
# rho_loc = prepData['plateau0']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [80949], 'sweep': [7], 'plateau': [0], 'NB1': [675],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [7,14]
ind_aval = None#[0,9]
ind_turb_pos = [17,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949],'sweep': [7], 'plateau': [1],  'NB1': [675],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

#%%
prepData = a.prepare_coherence_for_plot(8, x_norm='rho_s', retdata=True)


#%%

ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949], 'sweep': [8], 'plateau': [0], 'NB1': [675],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [7,14]
ind_aval = None#[0,9]
ind_turb_pos = [17,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949],'sweep': [8], 'plateau': [1],  'NB1': [675], 'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
    
#%%
prepData = a.prepare_coherence_for_plot(9, x_norm='rho_s', retdata=True)


#%%

ind_turb = [9,15]
ind_aval = [0,5]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949], 'sweep': [9], 'plateau': [0], 'NB1': [675],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
ind_turb = [7,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949],'sweep': [9], 'plateau': [1],  'NB1': [675],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

#%%

prepData = a.prepare_coherence_for_plot(10, x_norm='rho_s', retdata=True)


#%%

ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [15,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [80949], 'sweep': [9], 'plateau': [0], 'NB1': [675],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)


''' Second plateau is out of the heating phase'''

# ind_turb = [7,15]
# ind_aval = None#[0,9]
# ind_turb_pos = [16,21]
# delta=prepData['plateau1']['delta']
# maxcorr=prepData['plateau1']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau1']['rho_s_loc']
# rho_loc = prepData['plateau1']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [80949],'sweep': [9], 'plateau': [1],  'NB1': [675],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



#%%
a = CorrelationAnalysis(82543, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)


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

new_row = pd.DataFrame({'shot': [82543], 'sweep': [3], 'plateau': [0], 'NB1': [340],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)


''' VERY BAD SIGNAL '''

# ind_turb = None#[7,15]
# ind_aval = None#[0,9]
# ind_turb_pos = [16,21]
# delta=prepData['plateau1']['delta']
# maxcorr=prepData['plateau1']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau1']['rho_s_loc']
# rho_loc = prepData['plateau1']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [82543], 'sweep': [3], 'plateau': [1], 'NB1': [340],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

# ind_turb = None#[7,15]
# ind_aval = None#[0,9]
# ind_turb_pos = [16,21]
# delta=prepData['plateau2']['delta']
# maxcorr=prepData['plateau2']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau2']['rho_s_loc']
# rho_loc = prepData['plateau2']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [82543], 'sweep': [3], 'plateau': [2], 'NB1': [340],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



#%%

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

new_row = pd.DataFrame({'shot': [82543], 'sweep': [4], 'plateau': [0], 'NB1': [340],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



# ind_turb = [7,13]
# ind_aval = None#[0,9]
# ind_turb_pos = [16,21]
# delta=prepData['plateau1']['delta']
# maxcorr=prepData['plateau1']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau1']['rho_s_loc']
# rho_loc = prepData['plateau1']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [82543], 'sweep': [4], 'plateau': [1], 'NB1': [340],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

# ind_turb = None#[7,15]
# ind_aval = None#[0,9]
# ind_turb_pos = [16,21]
# delta=prepData['plateau2']['delta']
# maxcorr=prepData['plateau2']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau2']['rho_s_loc']
# rho_loc = prepData['plateau2']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [82543], 'sweep': [4], 'plateau': [2], 'NB1': [340],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)


#%%

prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)

#%%

ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [16,20]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82543], 'sweep': [5], 'plateau': [0], 'NB1': [340],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [7,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82543], 'sweep': [5], 'plateau': [1], 'NB1': [340],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = None#[7,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82543], 'sweep': [5], 'plateau': [2], 'NB1': [340],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



#%%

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

new_row = pd.DataFrame({'shot': [82543], 'sweep': [6], 'plateau': [0], 'NB1': [340],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [7,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82543], 'sweep': [6], 'plateau': [1], 'NB1': [340],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

# ind_turb = None#[7,15]
# ind_aval = None#[0,9]
# ind_turb_pos = [16,21]
# delta=prepData['plateau2']['delta']
# maxcorr=prepData['plateau2']['maxcorr']
# err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
# rho_s = prepData['plateau2']['rho_s_loc']
# rho_loc = prepData['plateau2']['rho_loc']
# ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

# new_row = pd.DataFrame({'shot': [82543], 'sweep': [6], 'plateau': [2], 'NB1': [340],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

#%%
a = CorrelationAnalysis(82545, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)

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

new_row = pd.DataFrame({'shot': [82545], 'sweep': [3], 'plateau': [0], 'NB1': [800],'NB2': [230],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [3], 'plateau': [1], 'NB1': [800],'NB2': [230], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = [6,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,20]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [3], 'plateau': [2], 'NB1': [800],'NB2': [230], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

#%%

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

new_row = pd.DataFrame({'shot': [82545], 'sweep': [4], 'plateau': [0], 'NB1': [800],'NB2': [230],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [4], 'plateau': [1], 'NB1': [800],'NB2': [230], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = [9,14]
ind_aval = None#[0,9]
ind_turb_pos = None#[16,20]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [4], 'plateau': [2], 'NB1': [800],'NB2': [230], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
#%%

prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)

#%%
ind_turb = [9,15]
ind_aval = [0,10]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [5], 'plateau': [0], 'NB1': [925],'NB2': [260],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [4,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [5], 'plateau': [1], 'NB1': [925],'NB2': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = [10,15]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [5], 'plateau': [2], 'NB1': [925],'NB2': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
#%%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)


#%%
''' NBI trip at the beginning of the sweep'''

ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [5], 'plateau': [0], 'NB1': [925],'NB2': [260],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [5], 'plateau': [1], 'NB1': [925],'NB2': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = [10,15]
ind_aval = [0,11]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82545], 'sweep': [5], 'plateau': [2], 'NB1': [925],'NB2': [260], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
    
#%%
a = CorrelationAnalysis(82556, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)

#%%

ind_turb = [3,15]
ind_aval = None#[0,4]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [3], 'plateau': [0], 'NB1': [500],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [2,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [3], 'plateau': [1], 'NB1': [500],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = [4,15]
ind_aval = None#[0,11]
ind_turb_pos = None#[16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False, caption=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [3], 'plateau': [2], 'NB1': [500],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
#%%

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

new_row = pd.DataFrame({'shot': [82556], 'sweep': [4], 'plateau': [0], 'NB1': [500],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [6,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [4], 'plateau': [1], 'NB1': [500],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = [9,15]
ind_aval = None#[0,10]
ind_turb_pos = [18,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [4], 'plateau': [2], 'NB1': [500],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
    
#%%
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

new_row = pd.DataFrame({'shot': [82556], 'sweep': [5], 'plateau': [0], 'NB1': [340],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [4,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [4], 'plateau': [1], 'NB1': [340],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = None#[10,15]
ind_aval = None#[0,11]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [4], 'plateau': [2], 'NB1': [340],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
#%%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)

#%%
ind_turb = [5,15]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [6], 'plateau': [0], 'NB1': [340],'NB2': [0],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)



ind_turb = [7,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [6], 'plateau': [1], 'NB1': [340],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)

ind_turb = [9,15]
ind_aval = None#[0,11]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82556], 'sweep': [6], 'plateau': [2], 'NB1': [340],'NB2': [0], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc, new_row], ignore_index=True)
    
    
#%%
if save_df:
    data_path='/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc.to_csv(data_path + 'AmpCorrelationLengthHydrogenNBIPostdocspc.csv', index=False)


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


dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.DataFrame(columns = ['shot', 'sweep', 'plateau', 'ECH', 'rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval', 'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])

save_df = True

#%% 
a = CorrelationAnalysis(82549, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)


#%%

ind_turb = [5,12]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
ind_aval_exclude = [1]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_aval_exclude, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [3], 'plateau': [0], 'ECH': [775],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [5,15]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [3], 'plateau': [1], 'ECH': [775],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_nbi_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [7,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [3], 'plateau': [2], 'ECH': [775],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

#%%
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)



#%%

ind_turb = [4,14]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
ind_aval_exclude = [1]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_aval_exclude, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [4], 'plateau': [0], 'ECH': [775],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [5,15]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [4], 'plateau': [1], 'ECH': [775],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = None#[3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [4], 'plateau': [2], 'ECH': [775],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)



#%%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)



#%%
ind_turb = [5,14]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
ind_aval_exclude = None#[1]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_aval_exclude, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [5], 'plateau': [0], 'ECH': [910],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [5], 'plateau': [1], 'ECH': [910],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [5], 'plateau': [2], 'ECH': [910],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)


#%%
# 
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)

#%%
ind_turb = [5,14]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
ind_aval_exclude = None#[1]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_aval_exclude, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [6], 'plateau': [0], 'ECH': [910],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [5,15]
ind_aval = [0,6]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [6], 'plateau': [1], 'ECH': [910],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [3,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82549], 'sweep': [6], 'plateau': [2], 'ECH': [910],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)
    
#%%
a = CorrelationAnalysis(82563, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)


#%%
ind_turb = [5,14]
ind_aval = [0,6]
ind_turb_pos = [16,21]
ind_aval_exclude = None#[1]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_aval_exclude, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [3], 'plateau': [0], 'ECH': [910],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [9,15]
ind_aval = [6,10]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [3], 'plateau': [1], 'ECH': [910],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [4,13]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [3], 'plateau': [2], 'ECH': [910],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)
    
    
#%%
prepData = a.prepare_coherence_for_plot(4, x_norm='rho_s', retdata=True)


#%%
ind_turb = [5,14]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
ind_aval_exclude = None#[1]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_aval_exclude, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [4], 'plateau': [0], 'ECH': [910],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [7,15]
ind_aval = [0,8]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [4], 'plateau': [1], 'ECH': [910],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [4,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [4], 'plateau': [2], 'ECH': [910],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

#%%
prepData = a.prepare_coherence_for_plot(5, x_norm='rho_s', retdata=True)


#%%
ind_turb = [4,14]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
ind_aval_exclude = None#[1]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_aval_exclude, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [5], 'plateau': [0], 'ECH': [1430],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [6,15]
ind_aval = [0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [5], 'plateau': [1], 'ECH': [1430],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [3,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [5], 'plateau': [2], 'ECH': [1430],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

#%%
prepData = a.prepare_coherence_for_plot(6, x_norm='rho_s', retdata=True)

#%%
ind_turb = [0,14]
ind_aval = None#[0,6]
ind_turb_pos = [16,21]
ind_aval_exclude = None#[1]
delta=prepData['plateau0']['delta']
maxcorr=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, exclude_aval=ind_aval_exclude, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [6], 'plateau': [0], 'ECH': [1430],'NB2': [190],'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [0,15]
ind_aval = None#[0,7]
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
maxcorr=prepData['plateau1']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau1']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [6], 'plateau': [1], 'ECH': [1430],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

ind_turb = [3,14]
ind_aval = None#[0,9]
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
maxcorr=prepData['plateau2']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau2']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, maxcorr,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [82563], 'sweep': [6], 'plateau': [2], 'ECH': [1430],'NB2': [190], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc = pd.concat([dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc, new_row], ignore_index=True)

#%%
if save_df:
    data_path='/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
    dfDoubleSlope_ampCorrel_hydrogen_ech_postdocspc.to_csv(data_path + 'AmpCorrelationLengthHydrogenECHPostdocspc.csv', index=False)
# %%
