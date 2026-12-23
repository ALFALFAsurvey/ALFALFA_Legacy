---
jupytext:
  formats: ipynb,md:myst
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.13
    jupytext_version: 1.19.8
kernelspec:
  display_name: Python 3 (ipykernel)
  language: python
  name: python3
---

# ALFALFA Moment Maps

This notebook reads in an ALFALFA grid (all four spectra ranges) and weights and produces moment 8 maps (maps of the maximum intensity at any frequency along a line of sight), either for the four separate spectral ranges, and all four combined. 

It can also overlay optical detections from Durbala et al. 2020 by calling out to Vizier. 

**Note**: You will need the ALFALFA 1044+13 grid in that data directory in order for this notebook to run successfully. You can obtain this by running the [download_example_data.py](../scripts/download_example_data.py) script in the scripts directory. If you wish to run this with other grids then you can find instructions for accessing the grids in the [grid_access.md](../docs/grid_access.md) file in the docs folder or illustrated instructions on the [wiki](https://github.com/ALFALFAsurvey/ALFALFA_Legacy/wiki/ALFALFA-Grid-Access).

```{code-cell} ipython3
import copy, os, sys
import astroquery
from astropy.coordinates import SkyCoord
import astropy.constants as const
from astropy.io import fits
from astropy.table import Table
import astropy.units as u
from astropy.wcs import WCS
from matplotlib import colors
import matplotlib.pyplot as plt
import numpy as np
from astroquery.vizier import Vizier
vizier_servers = astroquery.vizier.conf.servers_list

#Add the scripts directory path
scripts_path = os.path.abspath("../scripts")
sys.path.append(scripts_path)

from load_grid import load_grid, load_cont_grid

HI_restfreq = 1420405751.0 * u.Hz
```

```{code-cell} ipython3
#Define the path to the data
#You should already have run the data download script
cwd = os.getcwd()+'/'
data_path = cwd+'../data/A2010/pipeline.unknown_date/'
```

```{code-cell} ipython3
# Function to average the two polarizations together and return a fits HDU object with the same header
def avg_pol(file):
    stokesI = np.mean(file[0].data,axis=0)
    new_file = fits.PrimaryHDU(data=stokesI,header=file[0].header)
    return new_file
```

```{code-cell} ipython3
# Function to make a mom0 map with the option to clip at a given sigma value.
# If the grid is an 'a' grid, only make a mom0 using the low frequency portion of the grid.
# Returns a 2-d array.

# *** NOT USED IN THIS NOTEBOOK, BUT SAVED FOR POSTERITY AS AN ALTERNATIVE ***
def simp_mom0(file,sigma=False):

    rms = np.sqrt(np.mean(np.square(file.data[300].flatten())))
    
    if file.header['CRVAL3'] > 1400:  # hopefully catches all "a" grids and not the others.
        if sigma:
            blanked_cube = np.where(np.abs(file.data[0:550]) > sigma*rms, file.data[0:550], 0.)
            mom0 = np.sum(blanked_cube,axis=0)
        else:
            mom0 = np.sum(file.data[0:550,:,:],axis=0)
        print("I think this is a grid a")
    else:
        if sigma:
            blanked_cube = np.where(np.abs(file.data) > sigma*rms, file.data, 0.)
            mom0 = np.sum(blanked_cube,axis=0)
        else:
            mom0 = np.sum(file.data,axis=0)
        print("grid b,c, or d")
    
    return mom0
```

```{code-cell} ipython3
# Function to make a mom8 map with the option to clip at a given sigma value.  Mom8 is the max value along freq axis.
# If the grid is an 'a' grid, only make a mom0 using the low frequency portion of the grid.
# Returns a 2-d array.

def simp_mom8(cube,header,sigma=False):

    rms = np.sqrt(np.mean(np.square(cube[300].flatten())))
    
    if header['CRVAL3'] > 1400:  # hopefully catches all "a" grids and not the others.
        mom8 = np.max(cube[0:550,:,:],axis=0)
    else:
        mom8 = np.max(cube,axis=0)
    
    return mom8
```

```{code-cell} ipython3
# Function to calculate the frequency associated with a velocity.  Both are in the heliocentric frame.
def vhelio2freq(vhelio):
    z = vhelio / const.c
    freq = HI_restfreq/(1+z)
    return freq.decompose().to(u.Hz)
```

```{code-cell} ipython3
#Define the grid you are using
grid_ra = '1044'
grid_dec = '13'

#Use the load_grid function to load the cubes, the weights cubes, and WCS
freq_slice = 'a'
cube_a, freq_a, vel_a, grid_a_wcs, header_a, wgt_cube_a, wgt_header_a = load_grid(data_path,grid_ra,grid_dec,freq_slice,include_weights=True)

freq_slice = 'b'
cube_b, freq_b, vel_b, grid_b_wcs, header_b, wgt_cube_b, wgt_header_b = load_grid(data_path,grid_ra,grid_dec,freq_slice,include_weights=True)

freq_slice = 'c'
cube_c, freq_c, vel_c, grid_c_wcs, header_c, wgt_cube_c, wgt_header_c = load_grid(data_path,grid_ra,grid_dec,freq_slice,include_weights=True)

freq_slice = 'd'
cube_d, freq_d, vel_d, grid_d_wcs, header_d, wgt_cube_d, wgt_header_d = load_grid(data_path,grid_ra,grid_dec,freq_slice,include_weights=True)
```

```{code-cell} ipython3
# Normalize the data by the weights
cube_a_norm = copy.deepcopy(cube_a)
cube_b_norm = copy.deepcopy(cube_b)
cube_c_norm = copy.deepcopy(cube_c)
cube_d_norm = copy.deepcopy(cube_d)
cube_a_norm = cube_a_norm * wgt_cube_a / np.max(wgt_cube_a)
cube_b_norm = cube_b_norm * wgt_cube_b / np.max(wgt_cube_b)
cube_c_norm = cube_c_norm * wgt_cube_c / np.max(wgt_cube_c)
cube_d_norm = cube_d_norm * wgt_cube_d / np.max(wgt_cube_d)
```

```{code-cell} ipython3
# Optional: plot the location of the galaxies
# Open Durbala+2020 tables from CDS

# Loop over Vizier servers in case CDS is down
for server in vizier_servers:
    try:
        durb1 = Vizier(catalog="J/AJ/160/271/table1", columns=['*', '_RAJ2000', '_DEJ2000'], row_limit=-1, vizier_server=server).query_constraints()[0]
        durb2 = Vizier(catalog="J/AJ/160/271/table2", columns=['*', '_RAJ2000', '_DEJ2000'], row_limit=-1, vizier_server=server).query_constraints()[0]
        durb1_coord = SkyCoord(durb1['_RAJ2000'],durb1['_DEJ2000'],unit='deg')
        break
    except:
        print(f"Failed to connect to {server}")
```

```{code-cell} ipython3
fig = plt.figure()
fig_im, ax_im = plt.subplots(2, 2, figsize=(12,12), subplot_kw={'projection': grid_a_wcs.slice([0,1])}, squeeze=False)

durb1_freq = vhelio2freq(durb1['RVel'])

i,j,k = 0,0,0
for c,h,l in zip([cube_a_norm,cube_b_norm,cube_c_norm,cube_d_norm],[header_a,header_b,header_c,header_d],['Grid A','Grid B','Grid C','Grid D']):        
    # avergae polarizations
    avg_cube = np.mean(c,axis=0)
    mom8 = simp_mom8(avg_cube,h)
    fmin,fmax = h['CRVAL3'],h['CRVAL3']+h['CDELT3']*h['NAXIS3'] # COMMENT OUT IF NOT PLOTTING GALS
    durb1_subset = durb1_coord[(durb1_freq > fmin*u.MHz) & (durb1_freq < fmax*u.MHz)]                   # COMMENT OUT IF NOT PLOTTING GALS
    if i == 0:
        all_mom8 = mom8
    else:
        all_mom8 = np.concatenate((all_mom8,mom8))
    k = i
    if i >= 2:
        j,k = 1,i-2
    im = ax_im[j,k].imshow(mom8,norm=colors.LogNorm())
    ax_im[j,k].autoscale(False)
    ax_im[j,k].scatter_coord(durb1_subset,marker='s',color='white',facecolor='none',s=100)              # COMMENT OUT IF NOT PLOTTING GALS
    ax_im[j,k].set_title(l)
    if j==0:
        ax_im[j,k].coords[0].set_axislabel('')
        # ax_im[j,k].coords[0].set_ticklabel_visible(False)
    else:
        ax_im[j,k].coords[0].set_axislabel('Right Ascension')
    if k>=1:
        ax_im[j,k].coords[1].set_axislabel('')
        # ax_im[j,k].coords[1].set_ticklabel_visible(False)
    else:
        ax_im[j,k].coords[1].set_axislabel('Declination')
    i+=1
all_mom8 = all_mom8.reshape(4,-1,np.shape(all_mom8)[-1])
all_mom8 = np.max(all_mom8, axis=0)
```

```{code-cell} ipython3
fig = plt.figure(figsize=(10,10))
ax = fig.add_subplot(111,projection=grid_a_wcs.slice([0,1]))
im = ax.imshow(all_mom8,norm=colors.LogNorm())
ax.autoscale(False)
ax.scatter_coord(durb1_coord,marker='s',color='white',facecolor='none',s=150)
ax.coords[0].set_axislabel('Right Ascension',fontsize=18)
ax.coords[1].set_axislabel('Declination',fontsize=18)
ax.coords[0].set_ticklabel(size=14)
ax.coords[1].set_ticklabel(size=14)
ax.set_title('ALFALFA moment 8')
fig.colorbar(im)
```
