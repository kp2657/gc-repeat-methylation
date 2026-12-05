
import os,re,shutil,time,subprocess,concurrent.futures as cf
H=os.path.expanduser('~/'); P=H+'workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/'
LOG=open(P+'logs/cleanup_20261128.log','a')
def log(*a):
    LOG.write(' '.join(str(x) for x in a)+'\n'); LOG.flush()
t0=time.time(); fs=os.listdir(P); fset=set(fs)
tbi=[f for f in fs if f.endswith('.tbi')]
orph=[f for f in tbi if f[:-4] not in fset]
pys=[f for f in fs if f.endswith('.py')]
code=''.join(open(P+f,errors='ignore').read() for f in pys)
log('tbi',len(tbi),'orphans',len(orph),'code mentions .tbi',code.count('.tbi'),'tabix',code.count('tabix'))
if len(orph)==len(tbi) and code.count('.tbi')==0 and code.count('tabix')==0:
    def rm(f):
        try: os.remove(P+f); return 1
        except Exception as e: return 0
    with cf.ThreadPoolExecutor(32) as ex: n=sum(ex.map(rm,tbi))
    log('deleted tbi',n,round(time.time()-t0))
else: log('tbi NOT deleted (not all orphans or referenced)')
O=P+'outputs/cpg_all/'; A=O+'_pilot_archive/'; os.makedirs(A,exist_ok=True)
mv=[f for f in os.listdir(O) if (re.match(r'hapout[A-Z]?_',f) and not f.startswith('hapoutG_')) or re.search(r'covmatched|cpg_deficit',f)]
for f in mv: shutil.move(O+f,A+f)
log('archived pilot files',len(mv))
AS=P+'_archive_scripts/126_caller_iterations/'; os.makedirs(AS,exist_ok=True)
for f in ['126b_hap_outliers.py','126c_hap_outliers_cov.py','126d_hap_outliers_null.py','126e_hap_outliers_nohalves.py','126f_hap_windows_all.py']:
    if os.path.exists(P+f): shutil.move(P+f,AS+f); log('moved',f)
for f in ['126a_hap_cpg_extract.py.new']:
    if os.path.exists(P+f): os.remove(P+f); log('removed',f)
shutil.rmtree(P+'__pycache__',ignore_errors=True); log('pycache removed')
def first(f):
    for l in open(P+f,errors='ignore').read().splitlines()[:12]:
        l=l.strip().strip('"').strip("'")
        if l.startswith('#!') or not l: continue
        return l.lstrip('# ').strip()[:150]
    return ''
cur=sorted([f for f in os.listdir(P) if f.endswith('.py')],key=lambda s:(int(re.match(r'\d+',s).group()) if re.match(r'\d+',s) else 999,s))
md=['# Pipeline map (auto-generated 2026-11-28)','','Workspace bucket path: workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/','','## Scripts (in order; first docstring/comment line)']
md+=['- %s: %s'%(f,first(f)) for f in cur]
md+=['','## Archived caller iterations (_archive_scripts/126_caller_iterations): 126b-f, superseded by 126g (window-level, no halves, W 5-12)','','## Key data (outputs/cpg_all)',
'- hap_rows2/ + hap_rows2_index.npz: per-haplotype CpG rows, flank only, cov>=3 (read by 126g)',
'- persons_copy_from_home.txt: person order used by hap_rows2',
'- hapoutG_*_win_INTERNAL.csv: per-window outlier counts and covariates (126g full observed pass)',
'- _pilot_archive/: pilot outputs (hapout, hapoutC/N/A/W, covmatched); superseded',
'- raw/ -> packed by 100_cpg_all_pack.py into ~/cpg_packed (also copied to inputs/old_disk/)',
'- outlier_rows, paired_rows, cand_rows, region_means: inputs to Fig 2/Fig 3 scripts','',
'## Inputs copied from the old VM disk: inputs/old_disk/ (cpg_packed, trgt_parsed, cohort_v2)']
open(P+'PIPELINE_MAP.md','w').write('\n'.join(md)+'\n'); log('map written',len(cur),'scripts')
D=P+'inputs/old_disk/'; os.makedirs(D,exist_ok=True)
for d in ['trgt_parsed','cohort_v2','cpg_packed']:
    t1=time.time(); r=subprocess.run(['cp','-a',H+d,D],capture_output=True,text=True); log('copied',d,r.returncode,r.stderr[-200:],round(time.time()-t1),'s')
log('ALL DONE',round(time.time()-t0))
