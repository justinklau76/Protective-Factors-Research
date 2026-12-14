"""Generate the single forest plot in the streamlined manuscript."""
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
p=argparse.ArgumentParser(); p.add_argument('--results',default='results'); a=p.parse_args(); folder=Path(a.results)
labels={'activity':'Physical activity','bedtime':'Bedtime consistency','sleep':'Recommended sleep duration','screen':'Screen time','meals':'Family meals','communication':'Parent-child communication','volunteer':'Volunteering','support':'Neighborhood support','neighborhood_safety':'Neighborhood safety','school_safety':'School safety','mentor':'Adult mentor outside home','activities':'After-school activities','attendance':'Parent attendance at activities','parent_support':'Parental emotional support','amenities':'Neighborhood amenities'}
d=pd.read_csv(folder/'primary.csv').set_index('term').loc[list(labels)].reset_index()
fig,ax=plt.subplots(figsize=(9,6)); ax.axvline(1,ls='--',color='gray'); ax.axhspan(-.5,4.5,color='#e4ebf5')
for i,r in d.iterrows():
    color='#345b89' if r.q<.05 else '#808080'
    ax.errorbar(r.OR,i,xerr=[[r.OR-r.lower],[r.upper-r.OR]],fmt='o',capsize=3,color=color)
ax.set_yticks(range(len(d)),[labels[k] for k in d.term]); ax.invert_yaxis(); ax.set_xscale('log'); ax.set_xticks([.6,.7,.8,.9,1,1.2,1.4],['0.6','0.7','0.8','0.9','1.0','1.2','1.4']); ax.set_xlabel('Adjusted odds ratio (95% CI)'); fig.tight_layout(); fig.savefig(folder/'Figure_1_forest_plot.png',dpi=300); plt.close(fig)
