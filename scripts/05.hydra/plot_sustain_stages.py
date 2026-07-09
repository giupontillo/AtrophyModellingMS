#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jun 19 11:39:07 2026

@author: mbarrantescepas
"""

import os 
import numpy as np
import pandas as pd

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from enigmatoolbox.utils.parcellation import parcel_to_surface
from enigmatoolbox.plotting import plot_cortical
from enigmatoolbox.plotting import plot_subcortical

#%%

def load_csv_to_numpy(file_mapping, base_path):
    "reads multiple csv files into numpy arrays"
    arrays = {}
    for key, filename in file_mapping.items():
        arrays[key] = pd.read_csv(f"{base_path}/{filename}", header=None).to_numpy()
    return arrays


def plot_cortical_atrophy(atrophy, atlas, output_folder, filename, color_range=(0,20), cmap="RdBu_r"):
    #atrophy_ctx = atrophy.iloc[:,:-14] #remove subcortical 
    #atrophy_ctx.to_numpy()   
    atrophy_surf = parcel_to_surface(atrophy, atlas) 
    plot_cortical(array_name=atrophy_surf, surface_name="fsa5", size=(2000,1500), 
                  cmap=cmap, color_bar=True, color_range=color_range, 
                  #label_text={'left': ['left']},
                  screenshot=True, transparent_bg=False, 
                  filename=f"{output_folder}/{filename}.png")
    
def plot_subcortical_atrophy(atrophy, output_folder, filename, color_range=(0,10), cmap="RdBu_r"):
    #atrophy_sctx = atrophy.iloc[:,-14:] #remove cortical 
    #atrophy_sctx = atrophy_sctx.to_numpy().T.squeeze()     
    plot_subcortical(array_name=atrophy, ventricles=False, 
                     size=(2000,1500), cmap=cmap, color_bar=True, color_range=color_range, 
                     screenshot=True, transparent_bg=False,
                     filename=f"{output_folder}/{filename}.png")

#%%

# ################# read files ################# 
dir = "/data/anw/knw-work/g.pontillo/predictive_modelling/code/stats/AtrophyModelling"
atrophycross_dir = f'{dir}/scripts/05.hydra'
output_folder = f'{dir}/scripts/05.hydra/output'
os.makedirs(output_folder, exist_ok=True)

#%%
glasser_labels = pd.read_csv(f"{atrophycross_dir}/glasser_22_labels.csv", header=None)
glasser_fsa5 = pd.read_csv(f"{atrophycross_dir}/glasser_22_fsa5.csv")

glasser_360 =pd.read_csv('/data/anw/knw-work/g.pontillo/predictive_modelling/python-env/atrophymodelling/lib/python3.10/site-packages/enigmatoolbox-2.0.3-py3.10.egg/enigmatoolbox/datasets/parcellations/glasser_360_fsa5.csv')

#%%
subtype_1 = pd.read_csv(f"{atrophycross_dir}/subtype_1-number_of_subtypes_2_MS_names.txt", header=None)
subtype_2 = pd.read_csv(f"{atrophycross_dir}/subtype_2-number_of_subtypes_2_MS_names.txt", header=None)


#%%
def soften(rgb, factor=0.2):
    """factor=0 -> original color, factor=1 -> white"""
    rgb = np.array(rgb)
    white = np.array([1, 1, 1])
    return rgb * (1 - factor) + white * factor

colour_mat = np.array([
    [1, 1, 1],
    soften([1, 0, 0], 0.25),   # softened red
    soften([1, 0, 1], 0.25),   # softened pink
    [0, 0, 1]
])
#%%

#colour_mat = np.array([[1, 1, 1], [1, 0, 0], [1, 0, 1], [0, 0, 1]]) #[0.5, 0, 1], [0, 1, 1], [0, 1, 0.5]
custom_cmap = ListedColormap(colour_mat, name="custom_atrophy")

# OR smooth/gradient version
custom_cmap = LinearSegmentedColormap.from_list("custom_atrophy", colour_mat)

# register it so it can be looked up by name
mpl.colormaps.register(custom_cmap, name="custom_atrophy", force=True)
#%%

subtypes = {1: subtype_1, 2: subtype_2}
counts_dict = {}
mapped_dict = {}

subcortical_order = [
    'L_accumbens', 'L_amygdala', 'L_caudate', 'L_hippocampus',
    'L_pallidum', 'L_putamen', 'L_thalamus', 'L_ventricle',
    'R_accumbens', 'R_amygdala', 'R_caudate', 'R_hippocampus',
    'R_pallidum', 'R_putamen', 'R_thalamus', 'R_ventricle'
]

for i in [1, 2]:
    subtypes[i][0] = subtypes[i][0].str.replace(r'^\[\d+\]\s*', '', regex=True)
    subtypes[i][0] = subtypes[i][0].str.replace(r'_\d+$', '', regex=True)
    for j in range(2, 35, 8):
      
        counts = subtypes[i][0].iloc[:j].value_counts().reset_index()
        counts.columns = ['label', 'count']
        key = f'subtype_{i}_step_{j}'
        counts_dict[key] = counts
        
        #print(counts_dict[key]['label'].tolist())
        #print(glasser_labels[0].tolist()[:10])
        
        counts['label'] = counts['label'].replace('mt_complex_and_neighboring_visual_areas', 'mt+_complex_and_neighboring_visual_areas')
        mapping = dict(zip(counts['label'].str.lower(), counts['count']))
        mapped = glasser_labels[0].str.lower().map(mapping).fillna(0).astype(int)
        mapped_dict[key] = pd.DataFrame({'count': mapped}) #'label': glasser_labels[0],
        arr = mapped_dict[key]['count'].to_numpy().astype(float) #.reshape(1, 22)
        arr = np.insert(arr, 0, 0.0) 
        #mapped_dict[key]['count'] = mapped_dict[key]['count'].to_numpy().T.squeeze()
        plot_cortical_atrophy(arr, "glasser_22_fsa5", output_folder, key, color_range=(0,3), cmap="custom_atrophy")
        
        # --- subcortical ---
        subcort_mapping = {
            'l_accumbens': mapping.get('accumbens', 0),
            'l_amygdala': mapping.get('amygdala', 0),
            'l_caudate': mapping.get('caudate', 0),
            'l_hippocampus': mapping.get('hippocampus', 0),
            'l_pallidum': mapping.get('pallidum', 0),
            'l_putamen': mapping.get('putamen', 0),
            'l_thalamus': mapping.get('thalamus', 0),
            'l_ventricle': 0,
            'r_accumbens': mapping.get('accumbens', 0),
            'r_amygdala': mapping.get('amygdala', 0),
            'r_caudate': mapping.get('caudate', 0),
            'r_hippocampus': mapping.get('hippocampus', 0),
            'r_pallidum': mapping.get('pallidum', 0),
            'r_putamen': mapping.get('putamen', 0),
            'r_thalamus': mapping.get('thalamus', 0),
            'r_ventricle': 0,
        }

        arr_subcort = np.array([subcort_mapping[s.lower()] for s in subcortical_order], dtype=float)

        plot_subcortical(array_name=arr_subcort, size=(800, 400),
                         cmap="custom_atrophy", color_range=(0, 3),
                         color_bar=True,
                         screenshot=True,
                         filename=f"{output_folder}/{key}_subcortical.png")
        
