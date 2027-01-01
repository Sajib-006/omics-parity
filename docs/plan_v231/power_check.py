# Independent rerun with the real CBTN counts (stranded library, no cell lines). Labels only.
src=open('docs/plan_v231/power_e1.py').read().split("print('noise c:")[0]
src=src.replace("neff=r['neff'] * 667 / 972) if r['cohort'] == 'pbta'","neff=(92 if r['fam']=='type' else 4*55*193/248)) if r['cohort'] == 'pbta'")
exec(src)
import json
S=SETS['A main20 (no METABRIC, no NBL stage)']
C2=[C[r['i']] for r in S]; from collections import Counter
print(len(S),'tasks',len({r['cohort'] for r in S}),'cohorts',len({t['source'] for t in C2}),'sources',Counter(r['fam'] for r in S))
n={}
for t in C2:
    k=t['n']
    if t['cohort']=='pbta': k={'type':217,'grade':248}[t['family']]; n['pbta_'+t['family']]=k
    else: n[t['cohort']]=max(n.get(t['cohort'],0),k)
print('patients',sum(n.values()),n)
for mult in (1,):
  for c in (.22,.30,.45):
    for R in (1,.95,.90,.85):
        o=sim(S,R,c); print(c,R,'NI.85 %.3f NI.90 %.3f TOST %.3f'%(o['NI0.85'],o['NI0.9'],o['tost5']))
for c in (.33,.36,.38,.40): print('K1 search c',c,'gap SD at n120',round((TAU**2+KAP**2+c*c/120)**.5,4),'NI.85 at R=1: %.3f'%sim(S,1.0,c)['NI0.85'])
o=sim(S,1.0,.30,scale=0.6); print('weak labels x0.6: NI.85 %.3f'%o['NI0.85'])
o=sim(S,1.0,.30,scale=0.0); print('chance: NI.85 %.3f TOST %.3f'%(o['NI0.85'],o['tost5']))
