"""Check reported results, table structure and arithmetic; not an archaeological validation."""
from pathlib import Path
import numpy as np
import pandas as pd
P=Path(__file__).parent
read=lambda name: pd.read_csv(P/name)
a=read('age_profile.csv'); assert a['count'].sum()==27
assert a.loc[a.age_max_months<=5,'count'].sum()==10
s=read('seasonal_profiles.csv'); assert len(s)==18
for label,birth,spring,autumn in [('Settlement reference',305,14.09,9.65),('Settlement reference',1,11.48,4.48),('Settlement reference',75,8.81,4.08),('Young-selective',75,1.74,26.14)]:
    v=s[(s.profile==label)&(s.birth_peak==birth)&(s.birth_sd==25)].iloc[0]
    np.testing.assert_allclose([v.spring_pct,v.autumn_pct],[spring,autumn],atol=.015,rtol=0)
assert len(read('adult_sensitivity.csv'))==12
u=read('age_weight_sensitivity.csv'); assert len(u)==6 and (u.p05<=u.p95).all()
g=read('astronomy.csv'); np.testing.assert_allclose(g.geometric_declination_deg,[.72,-23.92,24.39],atol=.01)
assert ((g.sensitivity_low_deg<=[0,-24,24])&(g.sensitivity_high_deg>=[0,-24,24])).all()
m=read('scheduling.csv'); assert len(m)==18
for _,v in m.groupby(['birth_peak','target_day']): assert np.all(np.diff(v.sort_values('beta').window_pct)>=0)
r=read('synthetic_recovery.csv'); assert len(r)==24 and r.fraction_BF_gt_3.between(0,1).all()
for n,err,truth,rate in [(27,15,2,.52),(27,15,0,.075),(150,15,2,.89),(150,15,0,.035),(27,30,2,.14),(150,30,2,.55)]:
    val=r[(r.n==n)&(r.date_error_sd==err)&(r.true_beta==truth)&(r.birth_prior=='unknown')].fraction_BF_gt_3.iloc[0]
    np.testing.assert_allclose(val,rate,atol=.0051,rtol=0)
p=read('provisioning.csv'); assert len(p)==243
np.testing.assert_array_equal(p.annual_animals,p.animals_per_event*p.events_per_year)
np.testing.assert_array_equal(p.minimum_breeding_females,np.ceil(p.annual_animals/p.annual_available_animals_per_breeding_female))
v=p[(p.people==200)&(p.events_per_year==4)&(p.kg_per_person==.4)&(p.usable_kg_per_animal==12)&(p.annual_available_animals_per_breeding_female==.35)].iloc[0]
assert v.animals_per_event==7 and v.minimum_breeding_females==80
print('PASS: input totals, scenario dimensions, key manuscript values, scheduling monotonicity and provisioning arithmetic.')
