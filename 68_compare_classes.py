
import os,sys,pickle
HERE=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/')
L=open(HERE+'43_fig2_methylation_classes.py').read().split(chr(10))
exec(chr(10).join(L[0:11]))
M=pd.read_csv(C+'fig1/allele_anc_meta_cr2.csv'); M=M.rename(columns={M.columns[0]:'idx'}) if 'idx' not in M.columns else M
F=pd.read_csv(C+'fig1/rep_step_graded_final.csv').set_index('idx'); S=pickle.load(open(C+'fig1/rep_eqw_means.pkl','rb'))
rep=(M.q0<0.05)&(M.eff_m.abs()>=0.025)&M.agree
s=pd.DataFrame({'idx':M.idx.astype(int).values}); lab=np.array(['other']*len(s),dtype=object)
for i,(ix,r) in enumerate(zip(s.idx,rep)):
    if not r: continue
    lab[i]='unfittable' if ix not in F.index else {'step_off':'step','graded':'graded','unclassified':'poorfit'}[F.loc[ix,'cls']]
s['cls3']=lab
exec(chr(10).join(L[20:65]))
print(pd.Series(lab).value_counts().to_dict(),flush=True)
tot=pd.Series(cl).value_counts().to_dict(); print('annotated cl',tot)
def run(an,bn,title,name):
    a=(cl==an)&ok; b=(cl==bn)&ok
    d1=tab(a,b,FN,[feats[k] for k in FN]); d2=tab(a,b,MK,[(mot==k)&ok for k in MK])
    d1.to_csv(C+'fig1/'+name+'_element.csv',index=False); d2.to_csv(C+'fig1/'+name+'_motif.csv',index=False)
    print('==',title,'n',int(a.sum()),'vs',int(b.sum())); print(d1.round(2).to_string()); print(d2.round(2).to_string(),flush=True)
run('step','graded','STEP-OFF vs GRADED','cmp_step_graded')
call=np.where(np.isin(cl,['step','graded']),'callable',np.where(np.isin(cl,['poorfit','unfittable']),'notcall',cl)); 
cl_save=cl.copy(); cl=call
run('callable','notcall','CALLABLE vs NOT CALLABLE (replicated)','cmp_callable')
run('poorfit','unfittable','POORFIT vs UNFITTABLE','cmp_poor_unfit')
cl=cl_save
# numeric
rows=[]
for ix,c in zip(s.idx,s.cls3):
    if c=='other': continue
    e=M.set_index('idx').loc[ix]; r=dict(idx=ix,cls=c,abs_eff=abs(e.eff_m),k=e.k,n_pos=e.n_pos,n_neg=e.n_neg)
    if ix in S:
        x=S[ix]['x']; r.update(n_len=len(x),Lmin=x.min(),Lmax=x.max(),Lmed=float(np.median(x)),R=x.max()-x.min(),x0_rel=F.loc[ix,'x0_rel'],conc=F.loc[ix,'conc'],r2u=F.loc[ix,'r2u'],snru=F.loc[ix,'snru'])
    rows.append(r)
N=pd.DataFrame(rows); N.to_csv(C+'fig1/rep_numeric_by_class.csv',index=False)
print(N.groupby('cls')[['abs_eff','k','n_len','Lmed','R','x0_rel','conc']].median().round(2).to_string())
print(N.groupby('cls').size().to_dict())
from scipy.stats import mannwhitneyu
for col in ('abs_eff','n_len','Lmed','R','x0_rel'):
    a=N[N.cls=='step'][col].dropna(); b=N[N.cls=='graded'][col].dropna(); print(col,'step vs graded MWU p',round(mannwhitneyu(a,b).pvalue,4))
for col in ('abs_eff','k'):
    a=N[N.cls.isin(['step','graded'])][col].dropna(); b=N[N.cls.isin(['poorfit','unfittable'])][col].dropna(); print(col,'callable vs not MWU p',round(mannwhitneyu(a,b).pvalue,4),'med',round(a.median(),3),round(b.median(),3))
print('done',flush=True)
