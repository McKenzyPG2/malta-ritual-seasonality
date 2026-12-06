"""Desk-based model experiments. All unmeasured parameters are scenarios, not ancient estimates."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.special import logsumexp
from scipy.ndimage import gaussian_filter1d
from scipy.stats import norm
P=Path(__file__).parent
r=np.random.default_rng(20261206)
# Astronomy: published rounded sightlines (Lomsdalen 2013, pp.56–58).
lat=np.deg2rad(35+49.600/60)
def decl(A,h):
    A,h=np.deg2rad(A),np.deg2rad(h)
    return np.rad2deg(np.arcsin(np.sin(lat)*np.sin(h)+np.cos(lat)*np.cos(h)*np.cos(A)))
# Approximate 24-degree obliquity: solar longitude rather than historical calendar date.
obs=[('Central corridor',92,4),('Winter cross-jamb',120,0),('Summer cross-jamb',63,4.5)]
rows=[]
for name,a,h in obs:
    vals=decl(np.array([a-.5,a+.5])[:,None],np.array([h-.5-.8,h+.5])[None,:])
    rows.append([name,a,h,decl(a,h),vals.min(),vals.max()])
astr=pd.DataFrame(rows,columns=['sightline','azimuth_deg','horizon_deg','geometric_declination_deg','sensitivity_low_deg','sensitivity_high_deg'])
astr.to_csv(P/'astronomy.csv',index=False)
print(astr.round(3).to_string(index=False))
# M0/M1/M2: discrete circular density, age bands fixed to source or hypothetical selection.
x=np.arange(1,366); N=len(x)
ages=pd.read_csv(P/'age_profile.csv'); counts=ages['count'].to_numpy(); w=counts/counts.sum()
lo=ages.age_min_months.fillna(29).to_numpy(); hi=ages.age_max_months.fillna(60).to_numpy()
phase=lambda d,e: (d-e+182.5)%365-182.5
assert counts.sum()==27
# Age-stratum conditional distributions, marginal age weights held fixed under scheduling.
# Integral over within-category uniform ages; Gaussian birth and residual timing variance.
def base(mu,spread=25):
    sd=np.hypot(spread,10)
    a=lo[:,None]+(hi-lo)[:,None]*(np.arange(200)+.5)/200
    d=phase(x[None,None,:],mu+30.4*a[:,:,None]); z=np.exp(-.5*(d/sd)**2)+np.exp(-.5*((d+365)/sd)**2)+np.exp(-.5*((d-365)/sd)**2)
    z=z.mean(axis=1); return z/z.sum(axis=1,keepdims=True)
# beta is an illustrative log relative density weight, not a fitted culling hazard.
# A discrete two-equinox comparison is possible, but target is fixed in each experiment.
def target(b,beta,e):
    z=b*np.exp(beta*np.exp(-.5*(phase(x,e)/7)**2))[None,:]
    return z/z.sum(axis=1,keepdims=True)
def marginal(b): return w@b
B=np.arange(1,366,5); betas=np.arange(0,3.01,.25)
# Grid for spring scheduling; birth date unknown vs independently constrained.
G=np.array([[marginal(target(baseline,beta,79)) for beta in betas] for baseline in map(base,B)])
assert np.allclose(G.sum(axis=-1),1)
mu0=306; true_i=np.argmin(abs(B-mu0)); mu0=B[true_i]; true_j=np.where(betas==2)[0][0]
assert np.allclose(target(base(mu0),2,79).sum(axis=1),1)
assert np.allclose(marginal(target(base(mu0),0,79)),marginal(base(mu0)))
rows=[]
for mu in [1,75,305]:
    for e in [79,265]:
        for beta in [0,1,2]:
            v=marginal(target(base(mu),beta,e)); rows.append([mu,e,beta,100*v[abs(phase(x,e))<=15].sum()])
pd.DataFrame(rows,columns=['birth_peak','target_day','beta','window_pct']).to_csv(P/'scheduling.csv',index=False)
# Recovery of known synthetic parameters with multinomial data and uniform grid priors.
# Two settings: broad birth prior vs independent synthetic birth evidence SD=10 days.
rec=[]; examples=[]
for sigma in [0,15,30]:
    H=gaussian_filter1d(G,sigma,axis=-1,mode='wrap') if sigma else G
    H=H/H.sum(axis=-1,keepdims=True); logH=np.log(np.maximum(H,1e-300));
    for n in [27,150]:
      for j0 in [0,true_j]:
        truth=H[true_i,j0]; obs=r.multinomial(n,truth,size=200)
        ll=np.einsum('rd,ijd->rij',obs,logH)
        for prior in ['unknown','independent birth constraint']:
            lp=np.zeros(len(B)) if prior=='unknown' else -.5*(phase(B,mu0)/10)**2
            post=ll+lp[None,:,None];post-=logsumexp(post,axis=(1,2))[:,None,None]; post=np.exp(post)
            pb=post.sum(axis=1); pm=post.sum(axis=2); mean=pb@betas
            # Compare composite H0 with H1 using equal model prior and normalized parameter priors.
            # Uniform within each H1 beta-grid point; same normalized prior on birth.
            p_mu=lp-logsumexp(lp)
            l0=logsumexp(ll[:,:,0]+p_mu[None,:],axis=1)
            l1=logsumexp(ll[:,:,1:]+p_mu[None,:,None]-np.log(len(betas)-1),axis=(1,2))
            bf=l1-l0; detect=np.mean(bf>np.log(3)); rec.append([sigma,n,betas[j0],prior,np.median(mean),detect,np.median(bf)])
            if sigma==15 and n==27 and j0==true_j and prior=='unknown': examples.append(post[0])
re=pd.DataFrame(rec,columns=['date_error_sd','n','true_beta','birth_prior','median_posterior_mean_beta','fraction_BF_gt_3','median_log_BF']); re.to_csv(P/'synthetic_recovery.csv',index=False)
print(re[(re.date_error_sd==15)].round(3).to_string(index=False))
# M3 annual accounting: all parameters are explicitly hypothetical; no claims about real feast attendance.
from math import ceil
prov=[]
for people in [100,200,400]:
 for events in [1,2,4]:
  for kg in [.25,.4,.6]:
   for yield_ in [8,12,20]:
    per=ceil(people*kg/yield_)
    for surplus in [.2,.35,.5]:
     prov.append([people,events,kg,yield_,surplus,per,per*events,ceil(per*events/surplus)])
pr=pd.DataFrame(prov,columns=['people','events_per_year','kg_per_person','usable_kg_per_animal','annual_available_animals_per_breeding_female','animals_per_event','annual_animals','minimum_breeding_females']);pr.to_csv(P/'provisioning.csv',index=False)
print(pr[(pr.kg_per_person==.4)&(pr.usable_kg_per_animal==12)&(pr.annual_available_animals_per_breeding_female==.35)].to_string(index=False))
# Figures for manuscript; data-driven, not stylized reconstructions.
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':180})
fig,ax=plt.subplots(figsize=(7,3.5)); yy=np.arange(3);nom=astr.geometric_declination_deg.to_numpy();ax.errorbar(nom,yy,xerr=[nom-astr.sensitivity_low_deg,astr.sensitivity_high_deg-nom],fmt='o',capsize=4);ax.axvline(0,ls='--',c='gray');ax.axvline(-24,ls=':',c='gray');ax.axvline(24,ls=':',c='gray');ax.set_yticks(yy,astr.sightline);ax.set_xlabel('Celestial declination (degrees)');ax.set_title('Mnajdra South: sightline geometry and assumed sensitivity');ax.invert_yaxis();fig.tight_layout();fig.savefig(P/'astronomy.png',bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4)); p=examples[0]; im=ax.imshow(p.T,origin='lower',aspect='auto',extent=[B[0]-2.5,B[-1]+2.5,betas[0]-.125,betas[-1]+.125]);ax.scatter([mu0],[2],marker='x',s=75,label='Generating values');ax.set(xlabel='Mean birth phase (day)',ylabel='Scheduling log-weight β',title='Synthetic recovery: 27 animals, 15-day timing error');ax.legend();fig.colorbar(im,ax=ax,label='Posterior grid mass');fig.tight_layout();fig.savefig(P/'recovery.png',bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(figsize=(7,3.6));for_plot=pr[(pr.kg_per_person==.4)&(pr.usable_kg_per_animal==12)&(pr.annual_available_animals_per_breeding_female==.35)];
for people,g in for_plot.groupby('people'): ax.plot(g.events_per_year,g.minimum_breeding_females,'o-',label=f'{people} participants');
ax.set(xlabel='Gatherings per year',ylabel='Breeding females (conditional minimum)',title='Illustrative annual provisioning requirement');ax.set_xticks([1,2,4]);ax.legend();fig.tight_layout();fig.savefig(P/'provisioning.png',bbox_inches='tight');plt.close(fig)
