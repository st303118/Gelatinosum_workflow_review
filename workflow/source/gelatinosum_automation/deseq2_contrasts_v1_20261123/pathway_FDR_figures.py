"""Frozen FDR KO-evidence matrices and KGML reaction-layout figures; no enrichment."""
from pathlib import Path
import collections, hashlib, json, re, shutil, textwrap, xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch, Rectangle, FancyArrowPatch, Circle
from figure_common import B,P,R,O,CS,CL,INK,GRAY,sha,save,CAT,table,footer

CACHE=B/'gelatinosum_automation/monitoring/results_figure_package_v1_20261123/references'
CODES=['03010','00190','03040','04141','00010','00020']
NAMES={'03010':'Ribosome','00190':'Oxidative phosphorylation','03040':'Spliceosome',
       '04141':'Protein processing in endoplasmic reticulum','00010':'Glycolysis / gluconeogenesis','00020':'TCA cycle'}
STATES=['No candidate KO annotation','Multi-KO transcripts only','Single-KO, low expression support',
        'Supported, no FDR + twofold candidate','Higher FDR + twofold','Lower FDR + twofold','Opposing FDR + twofold transcripts']
COLORS=['#ffffff','#d8b882','#d8dde1','#86b5b0','#c55040','#3c78aa','#9367a1']
CMAP=ListedColormap(COLORS);NORM=BoundaryNorm(np.arange(-.5,7.5,1),7)
def names(path):
    out={}
    for line in path.read_text().splitlines():
        k,v=line.split('\t',1);assert k not in out;out[k]=v
    return out
def functional_label(k,kn,width=65):
    return k+'  '+textwrap.shorten(kn.get(k,'Reference orthology'),width=width,placeholder='...')
def state_info(rows,c):
    if rows is None or len(rows)==0:return {'state':0,'all_transcripts':0,'single_KO_transcripts':0,'expression_supported_single':0,'higher_FDR05_twofold_single':0,'lower_FDR05_twofold_single':0,'higher_FDR05_twofold_multi':0,'lower_FDR05_twofold_multi':0}
    rows=rows.drop_duplicates('transcript_id');s=rows[rows.single_KO_transcript];m=rows[~rows.single_KO_transcript]
    up=s[s[c+'_FDR05_twofold'] & (s[c+'_effect']>0)];dn=s[s[c+'_FDR05_twofold'] & (s[c+'_effect']<0)]
    sup=s[s[c+'_supported']]
    st=6 if len(up) and len(dn) else 4 if len(up) else 5 if len(dn) else 3 if len(sup) else 2 if len(s) else 1
    return {'state':st,'all_transcripts':len(rows),'single_KO_transcripts':len(s),
      'expression_supported_single':len(sup),'higher_FDR05_twofold_single':len(up),'lower_FDR05_twofold_single':len(dn),
      'higher_FDR05_twofold_multi':int((m[c+'_FDR05_twofold']&(m[c+'_effect']>0)).sum()),
      'lower_FDR05_twofold_multi':int((m[c+'_FDR05_twofold']&(m[c+'_effect']<0)).sum())}

def draw_matrix(code,ref,ev,kn,states):
    observed=set(ev.loc[ev.resource=='inclusive','KO'])&set(ref[code]);ks=sorted(observed)
    # Alphabetical KO ordering, independent of expression direction or significance.
    panels=[ks[i:i+64] for i in range(0,len(ks),64)];height=max(map(len,panels))*.235+2.5
    fig,axes=plt.subplots(1,len(panels),figsize=(10.3*len(panels),height),squeeze=False)
    exported=[]
    for ax,part in zip(axes.flat,panels):
        vals=[]
        for k in part:
            row=[]
            for resource in ['inclusive','conservative']:
                for c in CS:
                    s=states[(code,resource,k,c)];row.append(s['state'])
                    exported.append({'pathway_ID':code,'resource':resource,'KO':k,'reference_name':kn.get(k,''),'contrast':c,'state_label':STATES[s['state']],**s})
            vals.append(row)
        ax.imshow(vals,aspect='auto',interpolation='none',cmap=CMAP,norm=NORM)
        ax.set_yticks(range(len(part)),[functional_label(k,kn,62) for k in part],fontsize=7.3)
        ax.set_xticks(range(6),['H/M','L/M','H/L']*2,fontsize=9)
        ax.xaxis.tick_top();ax.tick_params(axis='both',length=0)
        ax.text(1,1.055,'Inclusive',transform=ax.get_xaxis_transform(),ha='center',fontsize=10,fontweight='bold')
        ax.text(4,1.055,'Conservative',transform=ax.get_xaxis_transform(),ha='center',fontsize=10,fontweight='bold')
        ax.axvline(2.5,color=INK,lw=1.6)
        ax.set_xticks(np.arange(-.5,6,1),minor=True);ax.set_yticks(np.arange(-.5,len(part),1),minor=True);ax.grid(which='minor',color='#edf0f2',lw=.5);ax.tick_params(which='minor',length=0)
        # Hatch only the specificity-review state, retaining every underlying record.
        for i,row in enumerate(vals):
            for j,v in enumerate(row):
                if v==1:ax.add_patch(Rectangle((j-.5,i-.5),1,1,facecolor='none',edgecolor='#8d754d',hatch='///',lw=0))
    fig.suptitle(f'{NAMES[code]} | KO component evidence',fontweight='bold',y=.997,fontsize=15)
    fig.legend(handles=[Patch(facecolor=COLORS[i],edgecolor='#9aa1a6',hatch='///' if i==1 else None,label=STATES[i]) for i in range(7)],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,.022),fontsize=9)
    fig.tight_layout(rect=[0,.145,1,.94],w_pad=3)
    footer(fig,'Rows: candidate-matched reference KOs | Colors summarize FDR/effect evidence, not pathway activity | White does not establish gene absence')
    nm=f'pathway_{code}_display_states.csv';table(pd.DataFrame(exported),nm)
    save(fig,'Pathway_'+code+'_component_evidence','pathways',NAMES[code]+': component evidence',
      'Rows are distinct candidate-matched reference KOs, in KO identifier order; functional labels come from the frozen reference-name snapshot. Three columns per resource show H/M, L/M and H/L. Red/blue require a FDR<0.05, at-least-twofold transcript assigned exactly one KO; purple preserves opposing FDR + twofold transcripts rather than forcing a mean direction. Green denotes expression-supported single-KO annotation without an FDR<0.05, at-least-twofold transcript; gray denotes lower support. Hatched tan denotes KOs supported only by multi-KO transcripts, retained with specificity caution. White means no candidate KO annotation in that resource, not biological absence. All transcripts and conflict flags remain in the underlying evidence table. This is a descriptive annotation diagram, without enrichment or pathway-activity inference; red/blue require transcript FDR<0.05 and abs(MLE log2FC)>=1.',
      'source_data/'+nm)

def render_layout(code,ref,ev,kn,cn,c,ci):
    root=ET.parse(CACHE/f'ko{code}.kgml').getroot();entries={e.get('id'):e for e in root.findall('entry')}
    xy={};dims={}
    for i,e in entries.items():
        g=e.find('graphics')
        if g is not None:xy[i]=(float(g.get('x')),float(g.get('y')));dims[i]=(float(g.get('width',8)),float(g.get('height',8)))
    # Diagram uses native reference coordinates and explicit KGML reactions only.
    coords=np.array(list(xy.values()));w=coords[:,0].max()-coords[:,0].min()+125;h=coords[:,1].max()-coords[:,1].min()+115
    fw=13.7 if w<h else 16.5;fh=fw*h/w+1.7
    fig,ax=plt.subplots(figsize=(fw,fh));ax.set_xlim(coords[:,0].min()-60,coords[:,0].max()+65);ax.set_ylim(coords[:,1].max()+60,coords[:,1].min()-55);ax.set_aspect('equal');ax.axis('off')
    node_records=[];edges=[];seen=set()
    for r in root.findall('reaction'):
        enzyme=r.get('id');rev=r.get('type')=='reversible'
        if enzyme not in xy:continue
        for kind,items in [('substrate',r.findall('substrate')),('product',r.findall('product'))]:
            for z in items:
                target=z.get('id')
                if target not in xy:continue
                a,b=(target,enzyme) if kind=='substrate' else (enzyme,target)
                key=(a,b,rev)
                if key in seen:continue
                seen.add(key);edges.append({'pathway_ID':code,'reaction':r.get('name'),'from_entry':a,'to_entry':b,'reference_reversible':rev})
                ax.add_patch(FancyArrowPatch(xy[a],xy[b],arrowstyle='<->' if rev else '->',mutation_scale=6,lw=.65,color='#a1a8ad',alpha=.7,shrinkA=6,shrinkB=6,zorder=1))
    for i,e in entries.items():
        if i not in xy:continue
        x,y=xy[i];g=e.find('graphics');typ=e.get('type');kw={'fontsize':5.3,'ha':'center','va':'center','color':INK,'zorder':4}
        if typ=='ortholog':
            keys=sorted(set(re.findall(r'K\d{5}',e.get('name',''))));within=sorted(set(keys)&set(ref[code]));rows=ev[(ev.resource=='inclusive')&ev.KO.isin(within)];info=state_info(rows,c);st=info['state'];ww,hh=dims[i]
            ax.add_patch(Rectangle((x-ww/2,y-hh/2),ww,hh,facecolor=COLORS[st],edgecolor='#7b858b',lw=.5,hatch='///' if st==1 else None,zorder=3))
            # Reference boxes often encode alternatives; label exact KO IDs, not a guessed gene.
            label=keys[0]+(f' +{len(keys)-1}' if len(keys)>1 else '')
            ax.text(x,y,label,**kw)
            node_records.append({'pathway_ID':code,'contrast':c,'reference_entry':i,'reference_KOs':';'.join(keys),'in_map_link_reference_KOs':';'.join(within),'reference_names':' | '.join(kn.get(k,k) for k in keys),'label':label,'state_label':STATES[st],**info})
        elif typ=='compound':
            key=e.get('name','').split()[0].split(':')[-1];label=cn.get(key,g.get('name',key)).split(';')[0]
            label=textwrap.shorten(label,width=26,placeholder='...')
            ax.add_patch(Circle((x,y),3.5,facecolor='white',edgecolor='#6e8088',lw=.7,zorder=3))
            ax.text(x+6,y-7,label,fontsize=6.1,ha='left',va='bottom',color=INK,zorder=5,bbox={'facecolor':'white','edgecolor':'none','alpha':.8,'pad':.2})
        elif typ=='map':
            title=g.get('name','').replace('\n',' ')
            if title.startswith('TITLE:'):continue
            ax.text(x,y,textwrap.fill(title,25),fontsize=6.5,ha='center',va='center',color='#7b858b',bbox={'facecolor':'#f3f5f6','edgecolor':'none','pad':2})
    fig.suptitle(f'{NAMES[code]} | {CL[ci]}\nInclusive candidate transcript evidence on the reference reaction layout',fontweight='bold',y=.992,fontsize=15)
    fig.legend(handles=[Patch(facecolor=COLORS[i],edgecolor='#939b9f',hatch='///' if i==1 else None,label=STATES[i]) for i in range(7)],loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,.022),fontsize=9)
    fig.subplots_adjust(left=.02,right=.98,top=.93,bottom=.15)
    footer(fig,'Reference: KEGG KGML ko'+code+' | Arrows: reference reactions, not measured flux | +N denotes additional reference KOs')
    nm=f'pathway_{code}_{c}_reference_nodes.csv';table(pd.DataFrame(node_records),nm);table(pd.DataFrame(edges),f'pathway_{code}_{c}_reference_edges.csv')
    save(fig,f'Pathway_{code}_{c}_reaction_layout','pathways',NAMES[code]+': '+CL[ci]+' reference layout',
      'Vector rendering of explicit KGML reaction coordinates and substrate/product relationships. Arrow direction/reversibility belongs to the general reference and does not represent measured reaction flux. Ortholog boxes show the first reference KO and +N for additional KOs, which can represent alternatives or subunits; the source node table preserves every KO and name. A box is colored from the union of its in-map FDR/effect evidence: opposing FDR + twofold directions remain purple. Matching any KO does not establish all subunits or the full reaction. Compounds use reference names. Neighboring reference boxes absent from the frozen map-to-KO link set are not colored from off-map annotations. No missing annotated box is evidence of gene absence. Conservative evidence is separately retained in the component matrices and full tables.',
      'source_data/'+nm)

def main():
    assert (O/'figure_catalog.json').exists() and not (O/'pathway_rendering.json').exists()
    initial=json.loads((O/'figure_catalog.json').read_text());CAT.extend(initial)
    for p in CACHE.iterdir():
        if p.is_file():shutil.copy2(p,O/'provenance'/p.name)
    kn=names(CACHE/'KEGG_ko_names.tsv');cn=names(CACHE/'KEGG_compound_names.tsv')
    for r in json.loads((CACHE/'reference_name_receipts.json').read_text()):assert sha(B/r['path'])==r['sha256']
    refs=json.loads((O/'provenance/reference_pathway_KOs.json').read_text())
    ev=pd.read_csv(O/'source_data/KO_transcript_evidence.tsv.gz',sep='\t',keep_default_na=False)
    for c in CS:ev[c+'_effect']=pd.to_numeric(ev[c+'_effect'],errors='coerce')
    assert not ev.duplicated(['resource','transcript_id','KO']).any()
    grouped={(g,k):z for (g,k),z in ev.groupby(['resource','KO'])}
    states={};rows=[];layout_audit=[]
    coverage=pd.read_csv(O/'tables/Table_pathway_component_coverage.csv',dtype={'pathway_ID':str})
    for code in CODES:
        kgmlkeys=set(re.findall(r'ko:(K\d{5})',(CACHE/f'ko{code}.kgml').read_text()));linked=set(refs[code])
        layout_audit.append({'pathway_ID':code,'linked_reference_KOs':len(linked),'KGML_KOs':len(kgmlkeys),'KGML_only':sorted(kgmlkeys-linked),'link_only':sorted(linked-kgmlkeys),'policy':'Coverage uses link reference; layout colors in-map intersection only'})
        for resource in ['inclusive','conservative']:
            matched=set(ev.loc[ev.resource==resource,'KO'])&linked
            single=set(ev.loc[(ev.resource==resource)&ev.single_KO_transcript,'KO'])&linked
            z=coverage[(coverage.resource==resource)&(coverage.pathway_ID==code)]
            if len(z):assert len(matched)==int(z.iloc[0].matched_KOs_all_assignments) and len(single)==int(z.iloc[0].matched_KOs_single_assignment_support)
            else:assert not matched
            for k in sorted(linked):
                for c in CS:
                    info=state_info(grouped.get((resource,k)),c);states[(code,resource,k,c)]=info
                    rows.append({'pathway_ID':code,'pathway_name':NAMES[code],'resource':resource,'KO':k,'reference_name':kn.get(k,''),'contrast':c,'state_label':STATES[info['state']],**info})
        draw_matrix(code,refs,ev,kn,states)
    table(pd.DataFrame(rows),'selected_pathways_all_reference_KO_states.csv')
    (O/'provenance/KGML_reference_intersection_audit.json').write_text(json.dumps(layout_audit,indent=2)+'\n')
    # Two metabolic examples with explicit reaction topology; other maps remain honest component matrices.
    for code in ['00020','00010']:
        for ci,c in enumerate(CS):render_layout(code,refs,ev,kn,cn,c,ci)
    # Supply simple color inputs for optional manual KEGG Mapper use; nothing is uploaded.
    dest=O/'source_data/KEGG_Mapper_color_inputs';dest.mkdir(exist_ok=True)
    for resource in ['inclusive','conservative']:
        for c in CS:
            data=[]
            for (g,k),z in sorted(grouped.items()):
                if g!=resource:continue
                st=state_info(z,c)['state'];data.append(k+'\t'+COLORS[st]+'\n')
            (dest/f'{resource}_{c}.txt').write_text(''.join(data))
    (O/'figure_catalog.json').write_text(json.dumps(CAT,indent=2)+'\n')
    (O/'pathway_rendering.json').write_text(json.dumps({'status':'rendered','pathways':CODES,'component_matrices':6,'reaction_layouts':6,'figure_total':len(CAT),'no_enrichment_or_new_search':True,'display_states':dict(enumerate(STATES))},indent=2)+'\n')
    print(json.dumps({'component_matrices':6,'reaction_layouts':6,'all_figures':len(CAT),'KGML_link_difference_counts':[{k:v for k,v in x.items() if k not in ['KGML_only','link_only','policy']}|{'KGML_only':len(x['KGML_only']),'link_only':len(x['link_only'])} for x in layout_audit]},indent=2))
if __name__=='__main__':main()
