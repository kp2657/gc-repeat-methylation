import pandas as pd,numpy as np
CA='/home/jupyter/workspace/workspace-outputs/20261117_AFF3_lrwgs_census/pipeline/outputs/cpg_all/'
D=pd.read_csv(CA+'fig3_susie_rule57_merged_INTERNAL.csv');F=D[D.final]
F2=F.drop_duplicates('idx')[['idx']].copy();F2.to_csv(CA+'fig3_final_set_susie_INTERNAL.csv',index=False);print('fig3 set loci',len(F2),'of calls',len(F))