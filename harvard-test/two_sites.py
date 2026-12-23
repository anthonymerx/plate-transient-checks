"""Which simultaneous pairs come from two places, from data/sites.csv and data/all-pairs.csv."""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
s=pd.read_csv(HERE/'data/sites.csv'); print('no answer',(s.site=='no answer').sum(),'blank',s.site.isna().sum()); s=s[s.site.notna()&(s.site!='no answer')]
g=s.groupby(['camera','year']).site.agg(lambda x:'/'.join(sorted(set(x)))); 
look={k:v for k,v in g.items()}
def where(cam,year): return look.get((cam,year)) or next((look[cam,y] for d in range(1,4) for y in (year-d,year+d) if (cam,y) in look),'?')
r=pd.read_csv(HERE/'data/all-pairs.csv'); 
for k in 'ab':
    r['cam_'+k]=r['plate_'+k].str[1:].str.replace(r'\d+$','',regex=True); r['yr']=(1858.877+r.start_a/365.25).astype(int); r['site_'+k]=[where(c,y) for c,y in zip(r['cam_'+k],r.yr)]
r['two']=(r.site_a!=r.site_b)&~r.site_a.str.contains('/|\\?')&~r.site_b.str.contains('/|\\?'); r['unsure']=r.site_a.str.contains('/|\\?')|r.site_b.str.contains('/|\\?')
def show(q,name):
    print(name,len(q),'pairs, %.0f sq deg h over pairs'%q.coverage.sum()); 
    if len(q): print(q.assign(k=[' + '.join(sorted(x)) for x in zip(q.cam_a+'@'+q.site_a,q.cam_b+'@'+q.site_b)]).groupby('k').agg(pairs=('hours','size'),cov=('coverage','sum'),first=('yr','min'),last=('yr','max'),hours=('hours','median')).sort_values('cov',ascending=False).round(1).head(14).to_string())
print(r.two.sum(),'two-site of',len(r),'; unsure',r.unsure.sum())
show(r[r.two],'ALL two-site'); show(r[r.two&(r.share>=.7)&(r.hours>=.4)&(r.area>=5)],'two-site, 24 min and 70% together')
for name in ('tuning','test'):
    t=pd.read_csv(HERE/f'pairs-{name}.csv').merge(r.assign(pa=r.plate_a.str[1:],pb=r.plate_b.str[1:])[['pa','pb','two','unsure']],left_on=['plate_a','plate_b'],right_on=['pa','pb'],how='left'); print(name,len(t),'two-site',int(t.two.sum()),'unsure',int(t.unsure.sum()),t[t.two==True].kind.value_counts().to_dict(), 'nights',t[t.two==True].night.nunique())
