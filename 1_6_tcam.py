# TCAM of species trajectories (weeks 5, 14, 21) - Figure 5F-G
# Barbara Verhaar, b.j.verhaar@amsterdamumc.nl
#
# Exports TCAM scores (df_plot.csv) and loadings (df_loadings.csv);
# PERMANOVA and plots are done in 1_7_tcam_plots.R.

import os

import numpy as np
import pandas as pd
from mprod import table2tensor
from mprod.dimensionality_reduction import TCAM

np.random.seed(1234)

# Data import (output of 1_5_tcam_prep.R)
os.makedirs("r_out/tcam/pythonoutput", exist_ok=True)
df1 = pd.read_csv("r_out/tcam_input.csv", sep=",")
df2 = df1.sort_values(by=['MouseID', 'Age_weeks'], ascending=[True, True])

# Every mouse needs a week-5 baseline for normalization
all_mice = set(df2['MouseID'].unique())
week5_mice = set(df2.loc[df2['Age_weeks'] == 5, 'MouseID'].unique())
missing_week5_mice = sorted(all_mice - week5_mice)
if missing_week5_mice:
    raise ValueError(f"Missing Age_weeks==5 baseline for mice: {missing_week5_mice}")

# log2 fold change of each species relative to week 5, per mouse
pseudocount = 0.1
species_cols = list(df2.columns[4:])  # ID, MouseID, Age_weeks, Group, then species
df3 = df2[['MouseID', 'Age_weeks'] + species_cols]\
    .set_index(['MouseID', 'Age_weeks'])\
    .groupby(level='MouseID')\
    .apply(lambda x: np.log2((x + pseudocount) / (x.loc[x.index.get_level_values('Age_weeks') == 5].mean() + pseudocount)))
if not np.isfinite(df3.to_numpy()).all():
    raise ValueError("Normalization produced non-finite values; check week-5 baseline and input abundances.")
df3.index = df3.index.droplevel(0)

# TCAM: minimal number of components such that total explained variance > 99%
tensor_data, mode1_map, mode3_map = table2tensor(df3, missing_flag=True)
mode1_reverse_map = {val: k for k, val in mode1_map.items()}
tcam = TCAM(n_components=None)
transformed_data = tcam.fit_transform(tensor_data)
rounded_expvar = np.round(100 * tcam.explained_variance_ratio_, 2)
factor_names = [f'F{i}:{val}%' for i, val in enumerate(rounded_expvar, start=1)]

# Scores per mouse, merged with sample metadata
df_tca = pd.DataFrame(transformed_data).rename(index=mode1_reverse_map)
df_tca.columns = factor_names
df_plot = df1[['MouseID', 'Age_weeks', 'Group']].merge(df_tca, left_on='MouseID', right_index=True)
df_plot.to_csv('r_out/tcam/pythonoutput/df_plot.csv', index=False)

# Species loadings
df_loadings = pd.DataFrame(tcam.mode2_loadings, index=df3.columns)
df_loadings.columns = factor_names
df_loadings.to_csv('r_out/tcam/pythonoutput/df_loadings.csv', index=True)
