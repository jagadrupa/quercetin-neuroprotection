import pandas as pd
p=pd.read_csv('poses.csv')
m=p[p['mode']==1]
assert len(m)==18 and len(m.groupby(['site','seed','interface']))==18
assert m.rmsd.max()<.401
q=m[m.site=='rim']
assert q.E185.min()>6 and q.EPJ_min.min()>4.53
assert len(p[p.site=='rim'])==53 and len(p[(p.site=='rim')&(p.E185<=4)&(p.D160<=4)])==6
f=pd.read_csv('panel.csv')
assert len(f)==218 and f.drug.is_unique
assert f[f.drug=='Quercetin'][['pairRank','panelRank','adjRank','bothRank','excessRank','medianRank']].eq(1).all().all()
assert (f.higher==4).sum()==105
assert round(f.panel.rank().corr(f.other15.rank()),3)==.922
assert len(pd.read_csv('subsets.csv').query('rank == 1'))==689
print('Verified 18 searches and 218 treatments.')
