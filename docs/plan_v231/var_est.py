import numpy as np, pandas as pd, sys, os, warnings
warnings.filterwarnings('ignore')
R='./'  # run from the project root
T=pd.read_csv(R+'docs/v229/tcga.csv'); O=pd.read_csv(R+'docs/v229/outside.csv')
nT={}
for t in T.task:
    nT[t]=sum(len(np.load(R+f'artifacts/v229/tcga/{t}/enet_mrna_f{f}.npz',allow_pickle=True)['idx']) for f in range(5))
T['n']=T.task.map(nT)
O['n']=[len(np.load(R+f'artifacts/v229/outside/{t}/enet_mrna.npz',allow_pickle=True)['patients']) for t in O.task]
ALL=['late_equal','enet_concat','xgboost','l2_concat']; M=['mrna_only_lr','enet_mrna','xgb_mrna','l2_mrna']
for D in (T,O):
    D['mean_all']=D[ALL].mean(1); D['mean_mrna']=D[M].mean(1)
PAIRS={'lr_late':('mrna_only_lr','late_equal'),'enet':('enet_mrna','enet_concat'),'xgb':('xgb_mrna','xgboost'),'l2':('l2_mrna','l2_concat'),'pick':('pick_mrna','pick_all'),'mean4':('mean_mrna','mean_all')}
def cr2(y,c):
    y=np.asarray(y,float); N=len(y); mu=y.mean(); V=0
    for g in np.unique(c):
        m=c==g; V+=(y[m]-mu).sum()**2/(1-m.sum()/N)
    return mu, np.sqrt(V)/N
def rep(D,name):
    print('==',name,'tasks',len(D),'clusters',D.cohort.nunique(),'median n',D.n.median())
    for k,(m,a) in PAIRS.items():
        ch=1/D.K.values; sm=D[m].values-ch; sa=D[a].values-ch; d=sm-sa; e=sm-0.9*sa
        mu,se=cr2(e,D.cohort.values); Rr=sm.mean()/sa.mean()
        # between-cohort share (one-way anova ICC, rough)
        g=D.assign(d=d).groupby('cohort').d; k0=len(D)/D.cohort.nunique()
        msb=(g.size()*(g.mean()-d.mean())**2).sum()/(D.cohort.nunique()-1); msw=((d-g.transform('mean'))**2).sum()/(len(D)-D.cohort.nunique())
        icc=max(0,(msb-msw)/(msb+(k0-1)*msw))
        print(f'{k:8s} skill_all {sa.mean():.3f} R {Rr:.3f} mean d {d.mean():+.4f} SD d {d.std(ddof=1):.4f} plainSE {d.std(ddof=1)/np.sqrt(len(d)):.4f} CR2se(e) {se:.4f} ICC {icc:.2f} corr(sm,sa) {np.corrcoef(sm,sa)[0,1]:.2f} SD s_a {sa.std(ddof=1):.3f}')
rep(T[~T.circular],'TCGA non-circular (10-fold CV means)')
rep(T[T.circular],'TCGA circular')
rep(O[O.set=='v222'],'outside30 (transfer, single test)')
rep(O,'outside40')
# noise vs n: SD of d in n bands, TCGA non-circular
Tn=T[~T.circular]
for k in ('pick','mean4','enet','lr_late'):
    m,a=PAIRS[k]; d=(Tn[m]-Tn[a]).values
    for lo,hi in ((0,250),(250,420),(420,2000)):
        s=(Tn.n>=lo)&(Tn.n<hi); print(k,f'n {lo}-{hi}',s.sum(),'SD d',round(d[s.values].std(ddof=1),4),'mean n',int(Tn.n[s].mean()))
    # method of moments: d^2 = tau2 + c2/n
    X=np.c_[np.ones(len(d)),1/Tn.n.values]; b=np.linalg.lstsq(X,(d-d.mean())**2,rcond=None)[0]; print('   fit tau2',b[0],'c2',b[1],' -> SD at n=120:',np.sqrt(max(b[0],0)+b[1]/120) if b[1]>0 else None)
# clinical TCGA tasks
clin=['f_cesc_grade','f_lihc_grade','f_paad_grade','m_hnsc_grade','m_prad_gleason','f_sarc_hist','f_thca_hist','m_blca_pap','m_kirp_type','kipan']
C=T[T.task.isin(clin)].copy(); C['s_all']=C.pick_all-1/C.K; C['s_m']=C.pick_mrna-1/C.K; C['d_pick']=C.s_m-C.s_all; C['d_mean4']=C.mean_mrna-C.mean_all
print(C[['task','n','K','s_all','s_m','d_pick','d_mean4']].round(3).to_string())
print('clinical: SD d_pick',C.d_pick.std(ddof=1).round(4),'SD d_mean4',C.d_mean4.std(ddof=1).round(4),'R pick',(C.s_m.sum()/C.s_all.sum()).round(3))
G=O[O.task.str.contains('grade')].copy(); G['s_all']=G.pick_all-1/G.K; G['s_m']=G.pick_mrna-1/G.K; G['d4']=G.mean_mrna-G.mean_all; G['s4']=G.mean_all-1/G.K
print(G[['task','n','K','s_all','s_m','s4','d4']].round(3).to_string())
