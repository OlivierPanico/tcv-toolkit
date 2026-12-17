#%%
import matplotlib.pyplot as plt
from diag_tcv.dbsAnalysis.beamtracing.beamtracingLocations import plot_beam_on_prof_list
plt.rcdefaults() # I don't know why but some scatter plots turn black without this

from diag_tcv.shotAnalysis.basicPlotting import plot_all_raw_list

label_list = ['Deuterium', 'Hydrogen']
color_list = ['blue', 'red']


# %% 
########################################################
########################################################
########################################################
#                       NBI
########################################################
########################################################
########################################################

#%% GOOD
shot_list = [81065, 80940]
timewindow_list = [[0.6, 0.8], [0.6, 0.8]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)

plot_beam_on_prof_list(shot_list, [4,4], 0.6, 1.05)

# %% GOOD?
shot_list = [81065, 80940]
timewindow_list = [[0.8, 1], [0.8, 1]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)

plot_beam_on_prof_list(shot_list, [5,5], 0.6, 1.05)

# %% BOF
shot_list = [81065, 80949]
timewindow_list = [[1.4, 1.6], [1.4, 1.6]]
axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)


# %% GOOD! 
shot_list = [81065, 80949]
timewindow_list = [[1.6, 1.8], [1.6, 1.8]]
axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)

plot_beam_on_prof_list(shot_list, [9,9], 0.6, 1.05)

# %% PAS BON

shot_list = [81084, 80940]
timewindow_list = [[0.8, 1], [0.8, 1]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-70, 0)


#%% OK

shot_list = [81069, 80940]
timewindow_list = [[1.4, 1.6], [1.4, 1.6]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)

#%% OK 
shot_list = [81069, 80940]
timewindow_list = [[1.6, 1.8], [1.6, 1.8]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)

#%% ok !
shot_list = [81069, 80949]
timewindow_list = [[0.8, 1], [0.6, 0.8]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)

#%% ok ish for ne (not Ti)

shot_list = [81065, 80949]
timewindow_list = [[1.6, 1.8], [1.4, 1.6]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)


#%% bof

shot_list = [81084, 80949]
timewindow_list = [[1.6, 1.8], [1.35, 1.4]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)



#%% NON : 82609 sweep 4 et 5 à jeter entièrement? 
shot_list = [82609, 82545]
timewindow_list = [[0.6, 0.8], [0.6, 0.8]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)


#%%
shot_list = [82609, 82545]
timewindow_list = [[0.8, 1], [0.8, 1]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)


#%% 82609 toujours mauvais 
shot_list = [82609, 82545]
timewindow_list = [[1.2, 1.5], [1.2, 1.5]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)

#%% NON 
shot_list = [82609, 82545]
timewindow_list = [[1.5, 1.8], [1.5, 1.8]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 6)
axs[1,1].set_ylim(-70, 0)

#%% Semble tres bon? 
shot_list = [82615, 82547]
timewindow_list = [[0.9, 1.2], [0.6, 0.9]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-70, 0)

plot_beam_on_prof_list(shot_list, [4,3], 0.6, 1.05)


#%% bof 
shot_list = [82615, 82547]
timewindow_list = [[0.9, 1.2], [0.9, 1.2]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-70, 0)

plot_beam_on_prof_list(shot_list, [4,3], 0.6, 1.05)

#%% BON
shot_list = [82615, 82547]
timewindow_list = [[1.5, 1.8], [1.2, 1.5]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-70, 0)

#%% BON
shot_list = [82607, 82556]
timewindow_list = [[0.6, 0.9], [0.6, 0.9]]


axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-70, 0)

plot_beam_on_prof_list(shot_list, [4,3], 0.6, 1.05)
#%% BON ish
shot_list = [82607, 82556]
timewindow_list = [[0.9, 1.2], [0.9, 1.2]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-70, 0)


#%% Bof 
shot_list = [82607, 82556]
timewindow_list = [[1.2, 1.5], [1.2, 1.5]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-70, 0)


#%% Mauvais 
shot_list = [82607, 82556]
timewindow_list = [[1.5, 1.8], [1.5, 1.8]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 0.6)
axs[0,1].set_ylim(0, 0.6)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-70, 0)


# %% 
########################################################
########################################################
########################################################
#                       ECH
########################################################
########################################################
########################################################


#%% TRES BON!
shot_list = [82611, 82549]
timewindow_list = [[0.9, 1.2], [0.6, 0.9]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 1)
axs[0,1].set_ylim(0, 0.5)
axs[1,0].set_ylim(0, 3)
axs[1,1].set_ylim(-20, 0)

plot_beam_on_prof_list(shot_list, [4,3], 0.6, 1.05)

#%% TRES BON! 
shot_list = [82611, 82549]
timewindow_list = [[1.5, 1.8], [1.2, 1.5]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 1)
axs[0,1].set_ylim(0, 0.5)
axs[1,0].set_ylim(0, 3)
axs[1,1].set_ylim(-20, 0)

plot_beam_on_prof_list(shot_list, [6,5], 0.6, 1.05)

#%% MAUVAIS MATCH DENSITE MAIS FORME SIMILAIRE
shot_list = [82612, 82563]
timewindow_list = [[0.9, 1.2], [0.6, 0.9]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 1)
axs[0,1].set_ylim(0, 0.5)
axs[1,0].set_ylim(0, 3)
axs[1,1].set_ylim(-20, 0)

plot_beam_on_prof_list(shot_list, [4,3], 0.6, 1.05)

#%% MAUVAIS MATCH DENSITE MAIS FORME SIMILAIRE
shot_list = [82612, 82563]
timewindow_list = [[1.5, 1.8], [1.2, 1.5]]

axs = plot_all_raw_list(shot_list, timewindow_list, cxrs_ti_sys_list=[[1,2,3,4], [1,2,3,4]], axs_xlim=[0.6,1.05],label_list=label_list, color_list=color_list)

axs[0,0].set_ylim(0, 1)
axs[0,1].set_ylim(0, 0.5)
axs[1,0].set_ylim(0, 4)
axs[1,1].set_ylim(-20, 0)

plot_beam_on_prof_list(shot_list, [6,5], 0.6, 1.05)












#%%

