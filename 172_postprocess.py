
# 172: post-process the overnight run: merge shards, BH per stratum, controls, direction/strata overlap, region-first summary, null calibration. Writes outputs/run_2026-12-01/SUMMARY.md + CSVs (aggregates only; person-level files stay INTERNAL).
import os,glob,json,numpy as np,pandas as pd
from scipy.stats import chi2
P=os.path.expanduser('~/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/');O=P+'outputs/';CA=O+'cpg_all/';R=O+'run_2026-12-01/'
CTRL={1409:'AFF3',10318:'LINGO3',3658:'FAM193B'}
def load(pre):
    fs=[f for f in sorted(glob.glob(CA+pre+'_s*_INTERNAL.csv')) if 'alleles' not in f]
    return pd.concat([pd.read_csv(f) for f in fs]).drop_duplicates('idx') if fs else None
def bh(p):
    o=np.argsort(p);r=np.empty(len(p));r[o]=np.arange(1,len(p)+1);q=p*len(p)/r;qs=np.minimum.accumulate(q[o][::-1])[::-1];out=np.empty(len(p));out[o]=np.minimum(qs,1);return out
def lam(p): return float(np.median(chi2.isf(np.clip(p,1e-300,1),1))/chi2.ppf(0.5,1))
L=['# Overnight run summary (auto-generated)','']
rows=[];hs={}
for k in ['all','nc56','nc79','nc10p','shlo','shhi','gain','loss','all10k']:
    d=load('ovn_strat_'+k)
    if d is None: continue
    d=d.copy();d['bh']=bh(d.pperm.values);hs[k]=set(d[d.bh<0.05].idx.astype(int))
    row=dict(stratum=k,tested=len(d),hits_bh05=len(hs[k]),min_p=float(d.pperm.min()),lam=lam(d.pperm.values))
    for i,nme in CTRL.items():
        r=d[d.idx==i];row[nme+'_p']=float(r.pperm.iloc[0]) if len(r) else np.nan;row[nme+'_nal']=int(r.ncalled_alleles.iloc[0]) if len(r) else 0
    rows.append(row);d.to_csv(R+'strat_%s_merged_INTERNAL.csv'%k,index=False)
if rows:
    T=pd.DataFrame(rows);T.to_csv(R+'strata_summary.csv',index=False);L+=['## Length test by call stratum (permutation p, BMAX per stage; BH over tested loci in stratum)','',T.round(4).to_markdown(index=False),'']
    if 'all' in hs:
        ov=[dict(stratum=k,hits=len(v),shared_with_all=len(v&hs['all']),new_vs_all=len(v-hs['all'])) for k,v in hs.items() if k!='all']
        L+=['## Hit-set overlap with the unstratified test','',pd.DataFrame(ov).to_markdown(index=False),'']
    if 'gain' in hs and 'loss' in hs:
        g,l=hs['gain'],hs['loss'];L+=['## Direction','','gain-only %d, loss-only %d, both %d'%(len(g-l),len(l-g),len(g&l)),'']
d=load('ovn_reg170')
if d is not None:
    d.to_csv(R+'region170_features_INTERNAL.csv',index=False);c=d[d.get('called',False)==True]
    L+=['## Region-first allele-level (flank CpGs, cross-fit)','','loci with a result %d; called (both halves, same sign, p<0.05, >=5 CpGs) %d'%(len(d),len(c))]
    if len(c):
        L+=['sign: %d positive / %d negative; median region CpGs %d'%((c.regA_sign>0).sum(),(c.regA_sign<0).sum(),c.regA_n.median())]
        L+=['step_r2 minus lin_r2 > 0.05: %d; frac_hi median %.3f; frac_hi < 0.10: %d; frac_hi >= 0.25: %d'%(((c.step_r2-c.lin_r2)>0.05).sum(),c.frac_hi.median(),(c.frac_hi<0.10).sum(),(c.frac_hi>=0.25).sum())]
        for i,nme in CTRL.items():
            r=c[c.idx==i]
            if len(r): L+=['%s: region %d..%d (%d CpGs), step_r2 %.3f lin_r2 %.3f frac_hi %.3f'%(nme,r.regA_lo.iloc[0],r.regA_hi.iloc[0],r.regA_n.iloc[0],r.step_r2.iloc[0],r.lin_r2.iloc[0],r.frac_hi.iloc[0])]
        try:
            pr=pd.read_csv(O+'fig1/primary_step_graded_pip95.csv');L+=['overlap with the 336 flank-based primary loci: %d of %d called'%(len(set(c.idx.astype(int))&set(pr.idx.astype(int))),len(c)),'flank primary loci with a region-first call: %d of %d'%(len(set(c.idx.astype(int))&set(pr.idx.astype(int))),len(pr))]
        except Exception as ex: L+=['(primary-set overlap failed: %s)'%repr(ex)[:80]]
    L+=['']
for nm,pre in [('Pseudo-null (lengths permuted within strata once)','ovn_null1'),('Cross-locus decoy (calls from another locus)','ovn_decoy5')]:
    d=load(pre)
    if d is not None: L+=['## '+nm,'','loci %d; lambda %.2f; frac p<0.05 %.3f; p<0.01 %.3f; BH<0.05 %d'%(len(d),lam(d.pperm.values),(d.pperm<0.05).mean(),(d.pperm<0.01).mean(),(bh(d.pperm.values)<0.05).sum()),'']
st=json.load(open(R+'status.json')) if os.path.exists(R+'status.json') else {}
L+=['## Stage status','']+['%s: %s %s'%(k,v.get('state'),v.get('shards_ok','')) for k,v in st.get('stages',{}).items()]
open(R+'SUMMARY.md','w').write(chr(10).join(L));print('postprocess ok',len(L))
