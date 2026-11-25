import json, statistics as st
rows=json.load(open('/home/claude/rasv2_pockets.json'))
for r in rows: r['lin']={(c,int(s)) for c,s in r['lin']}
o=json.load(open('/mnt/user-data/uploads/Downloads/syngap_rescreen/rasv2/original_pockets.json'))
# Preprint receptor chain A is human numbering minus 15. Verified two ways:
#   (1) preprint residues 387-662 are an exact sequence match to human alpha-1 402-677
#   (2) 54 of 54 preprint pocket residues keep their amino acid identity after the shift,
#       against 5 of 54 without it
# Chain R needs no shift (37 of 37 identical). Chain R residue 167 is not an amino acid
# in the preprint receptor (chain R is 1-166) and is dropped.
o={k:{('A',int(s)+15) if c=='A' else (c,int(s)) for c,s in v if not (c=='R' and int(s)==167)}
   for k,v in o.items()}
def jac(a,b): return len(a&b)/len(a|b) if (a|b) else 0.0
hdr='%-11s %4s %5s %-13s %-6s %-15s %s'
print(hdr%('preprint','nres','iface','Jaccard','repro','druggability','what the match is'))
print(hdr%('pocket','','','med (range)','/5','med (range)',''))
print('-'*96)
out={}
for k in sorted(o):
    per=[]
    for m in '01234':
        cand=[r for r in rows if r['m']==m]
        per.append(max(cand,key=lambda r:jac(o[k],r['lin'])))
    J=[jac(o[k],r['lin']) for r in per]; D=[r['drug'] for r in per]
    hits=sum(1 for x in J if x>=0.4)
    nR=sum(1 for c,s in o[k] if c=='R')
    kinds=['nucleotide' if r['nuc']>0.5 else ('interface' if r['iface'] else 'one chain') for r in per]
    kind=max(set(kinds),key=kinds.count)
    print(hdr%(k.replace('pocket_','pocket '),len(o[k]),'yes' if nR else 'no',
        '%.2f (%.2f-%.2f)'%(st.median(J),min(J),max(J)),'%d/5'%hits,
        '%.3f (%.3f-%.3f)'%(st.median(D),min(D),max(D)),kind))
    out[k]=dict(n=len(o[k]),iface=bool(nR),J=J,D=D,hits=hits,kind=kind,
                Jmed=st.median(J),Dmed=st.median(D),Dmax=max(D))
json.dump(out,open('/home/claude/jaccard_corrected.json','w'),indent=1)
