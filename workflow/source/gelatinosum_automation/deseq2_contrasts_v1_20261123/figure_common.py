from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
B=Path(__file__).resolve().parents[2];P=B/'data_for_gelatinosum_paper';R=P/'reporting_20261123'
O=P/'deseq2_FDR_results_20261123';OLD=P/'results_figure_package_20261123'
CS=['H_vs_M','L_vs_M','H_vs_L'];CL=['H vs M','L vs M','H vs L'];S=['L2','L3','L7','L8','M2','M6','M7','M8','H1','H2','H7','H8']
INK='#263746';GRAY='#77818a';UP='#bd4d38';DOWN='#356d9d';COL={'L':'#377eb8','M':'#5c9c68','H':'#d98e32'}
CAT=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})
def sha(p):
 import hashlib
 return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(df,name):df.to_csv(O/'source_data'/name,index=False)
def footer(fig,s):fig.text(.5,.01,s,ha='center',va='bottom',fontsize=8,color=GRAY)
def save(fig,name,section,title,caption,source,kind='new_FDR'):
 for ext in ['png','pdf','svg']:fig.savefig(O/'figures'/section/(name+'.'+ext),dpi=220,bbox_inches='tight',pad_inches=.16)
 plt.close(fig);CAT.append({'figure_id':name,'section':section,'title':title,'caption':caption,'source_data':source,'kind':kind,**{ext:str(Path('figures')/section/(name+'.'+ext)) for ext in ['png','pdf','svg']}})
