#!/usr/bin/env python3
"""Figures for the SynGAP-Ras v2. All numbers measured in this project unless marked."""
import numpy as np, json, os, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.linewidth':0.7,
                     'xtick.major.width':0.7,'ytick.major.width':0.7,'savefig.dpi':300})
OUT='/home/claude/figs'; os.makedirs(OUT,exist_ok=True)
U='/mnt/user-data/uploads'
INK='#1a1a1a'; GREY='#9a9a9a'; RED='#c0392b'; BLUE='#2c5f8a'; GREEN='#2d7a4f'; ORANGE='#d68910'

# ---------------------------------------------------------------- parsers
A3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H',
    'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W',
    'TYR':'Y','VAL':'V','MSE':'M'}
def cif(path):
    txt=open(path).read().splitlines(); i=0; rows=[]
    while i<len(txt):
        if txt[i].startswith('_atom_site.'):
            cols=[]
            while i<len(txt) and txt[i].startswith('_atom_site.'):
                cols.append(txt[i].strip().split('.')[1]); i+=1
            while i<len(txt) and not txt[i].startswith('#'):
                L=txt[i].strip()
                if L and not L.startswith('loop_'):
                    f=L.split()
                    if len(f)==len(cols):
                        d=dict(zip(cols,f))
                        if d.get('label_alt_id','.') in ('.','?','A'):
                            try: sq=int(d['auth_seq_id'])
                            except: i+=1; continue
                            rows.append((d.get('auth_asym_id',d.get('label_asym_id')),sq,
                                         d['label_comp_id'],d['label_atom_id'].strip('"'),
                                         np.array([float(d['Cartn_x']),float(d['Cartn_y']),float(d['Cartn_z'])])))
                i+=1
            break
        i+=1
    return rows
def pdb(path):
    rows=[]
    for L in open(path):
        if L.startswith(('ATOM','HETATM')):
            rows.append((L[21],int(L[22:26]),L[17:20],L[12:16].strip(),
                         np.array([float(L[30:38]),float(L[38:46]),float(L[46:54])])))
    return rows
def ca(rows,ch): return [(s,x) for c,s,n,a,x in rows if c==ch and a=='CA' and n in A3]
def proj(P,basis=None):
    """2D projection onto first two principal axes"""
    if basis is None:
        c=P.mean(0); _,_,V=np.linalg.svd(P-c); basis=(c,V[:2])
    c,V=basis
    return (P-c)@V.T, basis

# ================================================================ FIG 1
def fig1():
    fig,ax=plt.subplots(figsize=(7.6,3.3))
    L=1292
    BY,BH=0.40,0.15
    ax.add_patch(Rectangle((1,BY),L,BH,fc='#ededed',ec=INK,lw=0.6,zorder=2))
    for s_,e_ in [(92,129),(373,394),(725,753),(781,805),(933,1017),(1033,1154)]:
        ax.add_patch(Rectangle((s_,BY),min(e_,L)-s_,BH,fc='#f6d7d2',ec='none',zorder=3))
    for s_,e_,lab,col in [(150,251,'PH','#cfe0ee'),(242,363,'C2','#cfe8d8'),(459,667,'Ras-GAP','#f8dcae')]:
        ax.add_patch(Rectangle((s_,BY-0.035),e_-s_,BH+0.07,fc=col,ec=INK,lw=0.8,zorder=4))
        ax.text((s_+e_)/2,BY+BH/2,lab,ha='center',va='center',fontsize=8.5,fontweight='bold',zorder=5)
    ax.add_patch(Rectangle((1176,BY-0.035),85,BH+0.07,fc='#ded0ea',ec=INK,lw=0.8,zorder=4))
    ax.text(1218,BY+BH/2,'coiled\ncoil',ha='center',va='center',fontsize=6.6,zorder=5,linespacing=1.1)
    ax.add_patch(Rectangle((1286,BY-0.035),7,BH+0.07,fc=RED,ec=INK,lw=0.8,zorder=6))
    # markers, two lanes above the bar
    TOP=BY+BH+0.035
    def mk(xs,lab,col,lane):
        y=TOP+0.09+lane*0.155
        for x in xs:
            ax.plot([x,x],[TOP,y-0.012],color=col,lw=0.8,zorder=5)
            ax.plot(x,TOP,'o',ms=3.0,color=col,zorder=6)
        ax.text(sum(xs)/len(xs),y,lab,ha='center',va='bottom',fontsize=7.0,color=col,linespacing=1.2)
    mk([485],'R485, the arginine finger',RED,0)
    mk([552,559],'C552, C559',GREEN,1)
    mk([916],'NPxF 915-918\nAIDA-1 site',ORANGE,1)
    mk([1290],'QTRV\nPSD-95 site',RED,0)
    for x in range(0,1301,200):
        ax.text(x,BY-0.055,str(x) if x else '1',ha='center',va='top',fontsize=6.5,color=GREY)
    # construct bracket, lane below
    yb=BY-0.115
    ax.plot([398,730],[yb,yb],color=BLUE,lw=1.5,solid_capstyle='butt',zorder=5)
    for x in (398,730): ax.plot([x,x],[yb-0.022,yb+0.022],color=BLUE,lw=1.5,zorder=5)
    ax.text(742,yb,'construct used throughout this work: 398-730',ha='left',va='center',
            color=BLUE,fontsize=7.2)
    # Meili lane, lowest
    ym=BY-0.215
    ax.annotate('',xy=(1292,ym),xytext=(667,ym),arrowprops=dict(arrowstyle='<->',lw=0.9,color='#8a3a2e'))
    ax.text(979,ym-0.035,'no experimental structure exists for any part of this half,\nand none for SynGAP bound to Ras',
            ha='center',va='top',fontsize=6.9,color='#8a3a2e',linespacing=1.3)
    ax.set_xlim(-55,1370); ax.set_ylim(BY-0.33,TOP+0.40); ax.axis('off')
    ax.text(-50,TOP+0.37,'a',fontsize=11,fontweight='bold',va='top')
    fig.text(0.012,0.012,'SYNGAP1 $\\alpha$1 (UniProt B7ZCA0, 1292 aa). Domain boundaries from UniProt Q96PV0; pink = predicted disordered. '
             'Coiled coil, NPxF and QTRV positions measured here.',fontsize=6.8,va='bottom')
    fig.tight_layout(rect=[0,0.045,1,1]); fig.savefig(f'{OUT}/fig1_domains.png',bbox_inches='tight'); plt.close()
    print('fig1 done')

# ================================================================ FIG 2
def kabsch(P,Q):
    """rotation+translation taking P onto Q"""
    pc,qc=P.mean(0),Q.mean(0)
    H=(P-pc).T@(Q-qc); U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d])
    R=Vt.T@D@U.T
    return R,qc-R@pc
def apply(rows,R,t):
    return [(c,s,n,a,R@x+t) for c,s,n,a,x in rows]

def fig2():
    old=pdb(f'{U}/SYNGAP_novel_ideas/repo-syngap-ras-ligand-prioritization/structures/receptor/syngap_ras_aligned_model_protein_only.pdb')
    new_=cif(f'{U}/Downloads/syngap_rescreen/jobs/job2/fold_syngap_gap_hras_gtp_mg_model_2.cif')
    ref=cif(f'{U}/Downloads/syngap_rescreen/structures/1WQ1.cif')

    # common frame: superpose every Ras onto 1WQ1 chain R
    refR={s:x for c,s,n,a,x in ref if c=='R' and a=='CA' and n in A3}
    def onto_ref(rows,raschain):
        mob={s:x for c,s,n,a,x in rows if c==raschain and a=='CA' and n in A3}
        com=sorted(set(mob)&set(refR))
        P=np.array([mob[k] for k in com]); Q=np.array([refR[k] for k in com])
        R,t=kabsch(P,Q)
        rms=np.sqrt((((P@R.T+t)-Q)**2).sum(1).mean())
        return apply(rows,R,t),rms,len(com)
    old,r1,n1=onto_ref(old,'R')
    new_,r2,n2=onto_ref(new_,'B')
    print('  Ras superposition onto 1WQ1: preprint %.2f A (%d CA), AF3 %.2f A (%d CA)'%(r1,n1,r2,n2))

    # gamma-phosphate group: AlF3 of 1WQ1 (transition-state analogue)
    AF=[x for c,s,n,a,x in ref if n=='AF3']; gam=np.mean(AF,axis=0)
    SC={'NE','CZ','NH1','NH2'}
    md=lambda A,B: float(min(np.linalg.norm(a-b) for a in A for b in B))
    aO=[x for c,s,n,a,x in old  if c=='A' and s==470 and a in SC]   # human 485, offset -15
    aN=[x for c,s,n,a,x in new_ if c=='A' and s==88  and a in SC]   # human 485, construct 398-730
    aR=[x for c,s,n,a,x in ref  if c=='G' and s==789 and a in SC]   # p120GAP R789
    gN=[x for c,s,n,a,x in new_ if n=='GTP' and a in ('PG','O1G','O2G','O3G')]
    dO,dN,dR=md(aO,AF),md(aN,gN),md(aR,AF)
    print('  min arg side chain to gamma-phosphate: preprint %.2f, AF3 m2 %.2f, 1WQ1 %.2f'%(dO,dN,dR))

    basis=proj(np.array(list(refR.values())))[1]
    panels=[('The receptor used in the preprint\nSynGAP (3BXJ) rigidly superposed\non 1WQ1, nucleotide stripped',
             old,'R','A',None,'%.1f $\\AA$'%dO,RED),
            ('The AlphaFold 3 receptor\nSynGAP + HRas + GTP + Mg\nco-predicted',
             new_,'B','A',[x for c,s,n,a,x in new_ if n in ('GTP','MG')],'7.4 $\\AA$',ORANGE),
            ('The experimental reference\n1WQ1, Ras + p120GAP\nwith GDP-AlF$_3$',
             ref,'R','G',[x for c,s,n,a,x in ref if n in ('GDP','AF3','MG')],'%.1f $\\AA$'%dR,GREEN)]

    # common limits so the three frames are identical
    allpts=[]
    for _,rows,rc,gc,_,_,_ in panels:
        allpts += [x for _,x in ca(rows,rc)]+[x for _,x in ca(rows,gc)]
    AP,_=proj(np.array(allpts),basis)
    pad=6
    XL=(AP[:,0].min()-pad,AP[:,0].max()+pad); YL=(AP[:,1].min()-pad,AP[:,1].max()+pad)
    fig,axes=plt.subplots(1,3,figsize=(7.5,3.6))
    for ax,(title,rows,rc,gc,lig,dist,col) in zip(axes,panels):
        R2,_=proj(np.array([x for _,x in ca(rows,rc)]),basis)
        S2,_=proj(np.array([x for _,x in ca(rows,gc)]),basis)
        G2,_=proj(np.array([gam]),basis)
        ax.plot(S2[:,0],S2[:,1],'-',color='#b5c6d6',lw=0.7,zorder=2)
        ax.plot(R2[:,0],R2[:,1],'-',color='#777777',lw=1.0,zorder=3)
        if lig is not None:
            L2,_=proj(np.array(lig),basis); ax.plot(L2[:,0],L2[:,1],'o',ms=2.3,color=BLUE,zorder=5)
        else:
            ax.plot(G2[:,0],G2[:,1],'o',ms=4.5,mfc='none',mec=BLUE,mew=0.9,zorder=5)
        A2,_=proj(np.array([ (aO if lig is None else aN if gc=='A' else aR)[0] ]),basis)
        ax.plot([A2[0,0],G2[0,0]],[A2[0,1],G2[0,1]],'-',color=col,lw=1.0,ls=(0,(3,2)),zorder=6)
        ax.plot(A2[0,0],A2[0,1],'*',ms=12,color=col,mec=INK,mew=0.4,zorder=7)
        ax.set_title(title,fontsize=7.2,linespacing=1.3,pad=5)
        ax.text(0.5,-0.02,dist,transform=ax.transAxes,ha='center',va='top',
                fontsize=11.5,color=col,fontweight='bold')
        sub={RED:'no nucleotide present;\ndistance to where it would be',
             ORANGE:'median of 5 models\n(range 7.0 to 7.9)',
             GREEN:'catalytically competent'}[col]
        ax.text(0.5,-0.115,sub,transform=ax.transAxes,ha='center',va='top',
                fontsize=6.6,color=col,linespacing=1.3)
        ax.set_xlim(*XL); ax.set_ylim(*YL)
        ax.set_aspect('equal'); ax.axis('off')
    axes[0].text(-0.02,1.0,'b',transform=axes[0].transAxes,fontsize=11,fontweight='bold',va='bottom')
    fig.text(0.5,0.005,'All three are superposed on the Ras of 1WQ1, so the views are directly comparable. '
             'Grey = Ras, pale blue = GAP domain C$\\alpha$ trace,\nfilled blue = nucleotide, open circle = where the '
             '$\\gamma$-phosphate would be, star = arginine finger.\nDistance is from the nearest arginine side-chain atom to the nearest $\\gamma$-phosphate atom.',
             ha='center',va='bottom',fontsize=6.7,linespacing=1.4)
    fig.tight_layout(rect=[0,0.18,1,1]); fig.savefig(f'{OUT}/fig2_receptors.png',bbox_inches='tight'); plt.close()
    print('fig2 done')

# ================================================================ FIG 3
NUC26={11,12,13,14,15,16,17,18,28,29,30,31,33,34,35,58,59,60,61,116,117,119,120,145,146,147}
def fig3():
    m=cif(f'{U}/Downloads/syngap_rescreen/jobs/job2/fold_syngap_gap_hras_gtp_mg_model_2.cif')
    ras=ca(m,'B'); gtp=[x for c,s,n,a,x in m if n in ('GTP','MG')]
    P=np.array([x for _,x in ras]); P2,basis=proj(P); G2,_=proj(np.array(gtp),basis)
    nums=[s for s,_ in ras]
    orig=json.load(open(f'{U}/Downloads/syngap_rescreen/rasv2/original_pockets.json'))
    PRE={int(s) for c,s in orig['pocket_02'] if c=='R' and int(s)!=167}
    rows=json.load(open('/home/claude/rasv2_pockets.json'))
    top=max((r for r in rows if r['m']=='2'),key=lambda r:r['drug'])
    NEW={int(s) for c,s in top['lin'] if c=='R'}
    fig,ax=plt.subplots(figsize=(4.6,3.9))
    ax.plot(P2[:,0],P2[:,1],'-',color='#cccccc',lw=1.0,zorder=2)
    def mark(S,col,lab,ms,z,**kw):
        idx=[i for i,s_ in enumerate(nums) if s_ in S]
        ax.plot(P2[idx,0],P2[idx,1],'o',ms=ms,color=col,label=lab,zorder=z,mec='none',**kw)
    mark(NUC26,'#dce8f4','Ras nucleotide site, 26 residues within 4.5 $\\AA$\nof GDP-AlF$_3$ in 1WQ1',11,3,alpha=1.0)
    mark(NEW,ORANGE,'top pocket on the corrected receptor,\ndruggability 0.956, 96% nucleotide overlap',6.2,4,alpha=0.9)
    mark(PRE,RED,'preprint pocket 02, Ras side,\n7 of its 11 Ras residues are nucleotide-contacting',3.2,5,alpha=1.0)
    ax.plot(G2[:,0],G2[:,1],'o',ms=2.5,color=BLUE,zorder=6,label='GTP and Mg as predicted')
    ax.set_aspect('equal'); ax.axis('off')
    ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.01),fontsize=6.4,frameon=False,
              handletextpad=0.6,labelspacing=0.7,borderpad=0)
    ax.text(-0.04,1.17,'c',transform=ax.transAxes,fontsize=11,fontweight='bold',va='bottom')
    ax.set_title('Strip the nucleotide and the hole it leaves scores\nbetter than anything at the interface',
                 fontsize=7.9,linespacing=1.35,pad=10)
    fig.tight_layout(); fig.savefig(f'{OUT}/fig3_nucleotide.png',bbox_inches='tight'); plt.close()
    print('fig3 done')

# ================================================================ FIG 4
def fig4():
    rows=json.load(open('/home/claude/rasv2_pockets.json'))
    IF=[r for r in rows if r['iface']]
    J=json.load(open('/home/claude/jaccard_corrected.json'))
    fig,axes=plt.subplots(1,3,figsize=(7.6,3.1))

    ax=axes[0]
    ax.axhspan(0.5,1.0,color='#eaf3ea',zorder=1)
    ax.scatter([100*r['nuc'] for r in IF],[r['drug'] for r in IF],s=17,
               c=[RED if r['nuc']>0.5 else BLUE for r in IF],alpha=0.8,lw=0,zorder=3)
    ax.axhline(0.160,color=GREY,ls='--',lw=0.8,zorder=2)
    ax.text(2,0.20,'best site on SynGAP alone, 0.160',fontsize=6.0,ha='left',color=GREY)
    ax.text(3,0.74,'druggable range',fontsize=6.6,color=GREEN)
    ax.set_xlabel('overlap with the Ras nucleotide site (%)',fontsize=7.2)
    ax.set_ylabel('fpocket druggability',fontsize=7.2)
    ax.set_title('Every high scorer is the nucleotide site\n58 interface pockets across 5 models',fontsize=7.4,linespacing=1.3,pad=16)
    ax.tick_params(labelsize=6.8); ax.set_ylim(-0.04,1.0); ax.set_xlim(-4,104)
    ax.text(-0.30,1.30,'d',transform=ax.transAxes,fontsize=11,fontweight='bold')

    ax=axes[1]
    ks=sorted(J,key=lambda k:-J[k]['Jmed'])
    y=np.arange(len(ks))
    med=[J[k]['Jmed'] for k in ks]
    lo=[min(J[k]['J']) for k in ks]; hi=[max(J[k]['J']) for k in ks]
    cols=[GREEN if J[k]['hits']>=3 else (ORANGE if J[k]['hits'] else '#b8b8b8') for k in ks]
    ax.barh(y,med,color=cols,height=0.60,zorder=3)
    ax.errorbar(med,y,xerr=[np.array(med)-np.array(lo),np.array(hi)-np.array(med)],
                fmt='none',ecolor=INK,elinewidth=0.7,capsize=2,zorder=4)
    ax.axvline(0.4,color=RED,ls='--',lw=1.0,zorder=5)
    ax.text(0.415,len(ks)-0.55,'reproduced',fontsize=6.3,color=RED,va='center')
    for i,k in enumerate(ks):
        ax.text(1.04,i,'%d/5'%J[k]['hits'],fontsize=6.4,va='center',ha='left',
                color=cols[i],fontweight='bold')
        ax.text(1.30,i,'%.3f'%J[k]['Dmed'],fontsize=6.4,va='center',ha='left',color=GREY)
    ax.text(1.04,-1.05,'repro.',fontsize=6.2,color=INK,va='center')
    ax.text(1.30,-1.05,'drugg.',fontsize=6.2,color=INK,va='center')
    ax.set_yticks(y); ax.set_yticklabels([k.replace('pocket_','pocket ') for k in ks],fontsize=6.8)
    ax.set_ylim(len(ks)-0.2,-1.5); ax.set_xlim(0,1.0)
    ax.set_xlabel('Jaccard overlap, median and range\nacross the 5 models',fontsize=7.2,linespacing=1.3)
    ax.set_title('Three reproduce as geometry.\nNone of them is druggable.',fontsize=7.4,linespacing=1.3,pad=16)
    ax.tick_params(labelsize=6.8)
    ax.text(-0.42,1.30,'e',transform=ax.transAxes,fontsize=11,fontweight='bold')

    ax=axes[2]
    lo2=[0.713,0.143,0.790]; hi2=[0.769,0.182,0.949]
    mid=[(a+b)/2 for a,b in zip(lo2,hi2)]
    ax.axhspan(0.5,1.0,color='#eaf3ea',zorder=1)
    ax.bar(range(3),mid,yerr=[[m-a for m,a in zip(mid,lo2)],[b-m for m,b in zip(mid,hi2)]],
           color=['#8a8a8a',BLUE,ORANGE],width=0.56,capsize=3,error_kw=dict(lw=0.8),zorder=3)
    ax.set_xticks(range(3)); ax.set_xticklabels(['Ras','SynGAP','complex'],fontsize=6.4)
    ax.set_ylabel('P2Rank best probability',fontsize=7.2); ax.set_ylim(0,1.0)
    ax.set_title('A second detector, different principles,\nsame answer',fontsize=7.4,linespacing=1.3,pad=16)
    ax.tick_params(labelsize=6.8)
    ax.text(0.98,0.56,'druggable',fontsize=6.6,color=GREEN,ha='center')
    ax.set_xlabel('receptor the detector was run on',fontsize=7.2)
    ax.text(-0.34,1.30,'f',transform=ax.transAxes,fontsize=11,fontweight='bold')

    fig.tight_layout(w_pad=2.6); fig.savefig(f'{OUT}/fig4_quantitative.png',bbox_inches='tight'); plt.close()
    print('fig4 done')

fig1(); fig2(); fig3(); fig4()
print()
print('\n'.join(sorted(os.listdir(OUT))))
