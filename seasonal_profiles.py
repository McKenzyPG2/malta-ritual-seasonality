"""M0/M1 scenario calculations and uncertainty; no observed death dates."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
P=Path(__file__).parent
p=pd.read_csv(P/'age_profile.csv'); counts=p['count'].to_numpy(); w=counts/counts.sum(); lo=p.age_min_months.fillna(29).to_numpy(); hi=p.age_max_months.fillna(60).to_numpy()
r=np.random.default_rng(20261206); n=500000; ix=r.choice(len(p),n,p=w); u=r.random(n); z=r.standard_normal(n); eps=r.normal(0,10,n); age=lo[ix]+u*(hi[ix]-lo[ix]); young=np.where(r.random(n)<.8,r.integers(5,8,n),r.integers(18,61,n)); phase=lambda d,e:(d-e+182.5)%365-182.5
rows=[]
for m,a in [('Young-selective',young),('Settlement reference',age)]:
 for b in [305,1,75]:
  for sd in [15,25,45]:
   x=b+sd*z+30.4*a+eps
   rows.append([m,b,sd,*[100*np.mean(abs(phase(x,e))<=15.5) for e in [79,265]]])
pd.DataFrame(rows,columns=['profile','birth_peak','birth_sd','spring_pct','autumn_pct']).to_csv(P/'seasonal_profiles.csv',index=False)
rows=[]
for upper in [48,60,84,120]:
 h=p.age_max_months.fillna(upper).to_numpy(); a=lo[ix]+u*(h[ix]-lo[ix])
 for b in [305,1,75]:
  x=b+25*z+30.4*a+eps;rows.append([upper,b,*[100*np.mean(abs(phase(x,e))<=15.5) for e in [79,265]]])
pd.DataFrame(rows,columns=['adult_upper_months','birth_peak','spring_pct','autumn_pct']).to_csv(P/'adult_sensitivity.csv',index=False)
# Conditional Dirichlet sensitivity, matching manuscript's continuous 31-day window.
r2=np.random.default_rng(42); ww=r2.dirichlet(counts+.5,20000); a=lo[:,None]+(hi-lo)[:,None]*(np.arange(1000)+.5)/1000; sd=np.hypot(25,10); rows=[]
for b in [305,1,75]:
 for e in [79,265]:
  centers=e+365*np.arange(-1,8); means=b+30.4*a
  q=sum(norm.cdf((c+15.5-means)/sd)-norm.cdf((c-15.5-means)/sd) for c in centers).mean(axis=1)
  draws=100*(ww@q);rows.append([b,e,100*w@q,*np.quantile(draws,[.05,.95])])
pd.DataFrame(rows,columns=['birth_peak','equinox_day','fixed_weight_pct','p05','p95']).to_csv(P/'age_weight_sensitivity.csv',index=False)
print(pd.read_csv(P/'age_weight_sensitivity.csv').round(3).to_string(index=False))

# Figure 3: annual distributions, computed from the same random draws as the table.
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
fig, axes = plt.subplots(3, 1, figsize=(7.4, 7.2), sharex=True, sharey=True)
for ax, b, title in zip(axes, [305, 1, 75], ['November birth peak', 'January birth peak', 'March birth peak']):
    for label, a in [('Young-selective', young), ('Settlement reference', age)]:
        d = (b + 25*z + 30.4*a + eps - 1) % 365 + 1
        hist, _ = np.histogram(d, bins=np.arange(1, 367))
        ax.plot(np.arange(1, 366), 100*gaussian_filter1d(hist.astype(float), 3, mode='wrap')/n, label=label)
    for e in [79, 265]:
        ax.axvspan(e-15.5, e+15.5, color='0.8', alpha=.3)
        ax.axvline(e, color='0.5', ls='--', lw=.8)
    ax.set_title(title, loc='left'); ax.set_ylabel('% per day')
axes[0].legend(loc='upper right', frameon=False)
axes[-1].set_xlabel('Annual phase (day; equinoxes 79 and 265)')
fig.tight_layout(); fig.savefig(P/'seasonal_profiles.png', dpi=180, bbox_inches='tight'); plt.close(fig)
