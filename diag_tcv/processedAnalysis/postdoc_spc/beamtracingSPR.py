#%%
import numpy as np
import matplotlib.pyplot as plt
import warnings
from DBS.beamtracing.src.tcv.io import retrieve_tcv_eq, load_TS_data
from DBS.beamtracing import Beam3dInterface, TCVDUALV, Equilibrium2d, DensityProf1d
from DBS import definitions

 # default values
machine, modex = 'tcv', 1
zshift = 0  # vertial offset [m]
Bscale = 1. # scale magnetic field strength

# main parameters:
anglepol = -44 
FreqGHz = [64, 63.8, 63.6, 63.4, 63.2, 63.0, 62.8, 62.6, 62.4, 62.2, 62.0,
 61.8, 61.6, 61.4, 61.2, 61.0, 60.8, 60.6, 60.4, 60.2, 60.0,
 59.8, 59.6, 59.4, 59.2, 59.0, 58.8, 58.6, 58.4, 58.2, 58.0,
 57.8, 57.6, 57.4, 57.2, 57.0, 56.8, 56.6, 56.4, 56.2, 56.0,
 54, 52, 50, 48]

shot, twindow, angletor = 82619,[1.6,1.7], 0
# shot, twindow, angletor = 81100,[1.2,1.3], 0


# time to chose for the equilibrium snapshot:
time = np.mean(twindow)

eq_npz_data = retrieve_tcv_eq(shot, override=False) # pulls the equilibrium data from the TCV database and stor/es it to file if not already present
equilibrium = Equilibrium2d.from_shot(machine, shot, time)
equilibrium.Btor *= Bscale
equilibrium.Bpol *= Bscale
equilibrium.Br *= Bscale
equilibrium.Bz *= Bscale
equilibrium.plot()

# load the density profile:
TS_data = load_TS_data(shot, override=False) # pulls the TS data from the TCV database and stores it to file if not already present

densityprof = DensityProf1d.from_shot(machine,shot,twindow, freeze_ped_fitparam='all') 
densityprof.plot(detailed=True)


#%%
launcher  = [TCVDUALV(freqGHz=f, anglepol=anglepol, angletor=angletor, modex=modex, zshift=zshift) for f in FreqGHz]

mode = 'X' if launcher[0].modex == 1 else 'O'
outpath = definitions.DATA_TMP_DIR / f'beam3d_tests/{shot}_{time}s_{mode}mode_{definitions.USER_SHORTNAME}.mat'
if not outpath.parent.exists():
    outpath.parent.mkdir(parents=True)


interface = Beam3dInterface(shot, launcher, densityprof, equilibrium ,outpath=outpath, nrays_radial=1, nrays_azimuthal=1)

#%%
interface.run_beam3d()
# give write permissions to the genrated file as it is temporary
import os
os.system(f'chmod -R 777 {outpath}')
        
#%%
outp = interface.fetch_result()

np.set_printoptions(threshold=20, precision=3)
from DBS.io.utils import run_line_magic
run_line_magic('matplotlib', 'widget')

from DBS.beamtracing.src.visualize import plot_beam
from DBS.io.utils import run_line_magic
import matplotlib.pyplot as plt
    
fig, ax = plt.subplots(figsize=(4, 6))
try:
    import tcv
    tcv.tcvview(shot, time, col='k', ports=True, linewidths=.6, levels_sol=[])
except ModuleNotFoundError:
    warnings.warn('Could not import tcv module, so not plotting the TCV vessel. If this was not intended, make sure you are on lac10 and have added /usr/local/mdsplus/python to your PYTHONPATH.')
    equilibrium.plot(ax=ax)    
   
for ifreq, freq in enumerate(FreqGHz):
    beam = outp.beam[ifreq]
    dif = outp.dif[ifreq]
    beami = outp.beami[ifreq]
    beami.diagnm = '' # 'tcvvx' or 'difdop', but not sure this is actually needed
    integopt = outp.integopt[ifreq]
    # fig, ax = plt.subplots()
    plot_beam(beam, dif, beami, ax=ax, central_ray=True,
                other_rays=False, label=f'{freq:.1f} GHz', lw=1)
    # indicate turning point:
    ax.plot(dif.x / 100, dif.z / 100, 'x', color=f'C{ifreq}', markersize=5)


ax.set_aspect('equal')
mode = 'X' if launcher[0].modex == 1 else 'O'
ax.text(0.99, 0.99, r'$\theta$ = {:.1f}$\deg$'.format(anglepol) + '\n' + r'$\varphi='+f'{angletor:.1f}$deg' + '\n' + r'$\Delta z = {:.1f}$cm'.format(zshift*100) + '\n' + f'{mode} mode', transform=ax.transAxes, ha='right', va='top')
ax.legend(loc='lower right')

print('anglepol = {}, zshift = {}:'.format(anglepol, zshift))
print(f'freq = {FreqGHz},\nrho = {outp.rho},\nkperp = {outp.k_perp * 2} cm-1\n')

ax.set_ylim(bottom=-0.3)
#%%
fig2, axs = plt.subplots(2,1, sharex=True)
axs[0].plot(outp.rho, outp.k_perp * 2, 'o')
kpara = [outp.dif[i].kpara for i in range(len(FreqGHz)) ]
axs[1].plot(outp.rho, kpara, 'o')
axs[0].set_ylabel('$k_\perp$ [rad/cm] (turbulence)')
axs[1].set_ylabel('$k_\parallel$ [rad/cm] (beam)')
axs[1].set_xlabel(r'$\rho_\psi$')
axs[0].grid(True)
axs[1].grid(True)


#%%
# data_path spr 
data_path_spr = "/home/panico/dataSPR/82619_1.5_ccf.txt"

# the file has two columns: rho and ccf
# the first line is the name of the colum 

data_spr = np.loadtxt(data_path_spr, skiprows=1)
rho_spr = data_spr[:,0]
ccf_spr = data_spr[:,1]

rho_spr, ccf_spr = np.array(rho_spr), np.array(ccf_spr)



rho_beammtracing_dbs = outp.rho


rho_beamtracing_oleg = [0.915203114421873, 0.932345318351512,	0.939637308336153,	0.943278003834867,	0.949393399156909,	0.956062912534171,	0.962588665784141,	0.968482643861816,	0.997705878796218,	1.00715850429457,	1.01804875132884,	1.02897852753010,	1.03941840115229]


fig3, ax3 = plt.subplots()
ax3.plot(rho_spr, ccf_spr, marker = '+', color='blue', label='SPR beamtracing')
ax3.plot(rho_beammtracing_dbs, ccf_spr, marker='x', color='red', label='DBS beamtracing')


#just do a scatter plot of the max of correlation repeated with the same length as rho_beamtracing_oleg
ax3.scatter(rho_beamtracing_oleg, [max(ccf_spr)]*len(rho_beamtracing_oleg), marker='o', color='green', label='Max correlation')

#ax3.set_yscale('log')
ax3.legend()

# %%
