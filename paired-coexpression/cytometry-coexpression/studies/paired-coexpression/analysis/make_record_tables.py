"""Reproduce the figure and decompose two-way agreement using the supplied aggregate ZIP.

    python analysis/make_record_tables.py

Python 3.9+, matplotlib. Counts are integer reconstructions. No donor records are used.
Data are secondary and exploratory. Source-only status requires the other record's
margins. It is a retrospective description, never a source-only decision rule.
"""
import csv
import hashlib
import io
from itertools import product
from pathlib import Path
from zipfile import ZipFile

GROUPS = ['FORT', 'R1_train', 'R1_validation', 'R1_test', 'R2']
KEY = 'group parent marker_A marker_B precision delta_pp'.split()
TARGETS = [('CD27', 'CD28'), ('CD57', 'CD27'), ('CD57', 'PD1')]
SIZES = dict(zip(GROUPS, (14, 50, 50, 53, 52)))

def require(test, reason):
    if not test:
        raise ValueError(reason)

def csvrows(z, name):
    with z.open('comparisons/' + name + '.csv') as f:
        return list(csv.DictReader(io.TextIOWrapper(f, encoding='utf-8-sig')))

def key(r):
    return tuple(r[c] for c in KEY)

def pct(m, n):
    return round(100*m/n, 6) if n else ''

def build(archive):
    with ZipFile(archive) as z:
        manifest = z.read('SHA256SUMS.txt').decode().splitlines()
        hashes = {name: digest for digest, name in (v.split(None,1) for v in manifest)}
        require(len(manifest)==len(hashes)==2 and len(z.namelist())==3 and
                set(hashes) == set(z.namelist())-{'SHA256SUMS.txt'}, 'Unexpected manifest')
        for path, dig in hashes.items():
            require(hashlib.sha256(z.read(path)).hexdigest()==dig, 'Hash mismatch for '+path)
        d = csvrows(z, 'gap_decisions')
        b = csvrows(z, 'transfer_agreement')
    gaps = {key(r): r for r in d}
    transfers = {(*key(r), r['source']):r for r in b}
    expected = {(g,p,a,b,prec,delta) for g,p,(a,b),prec,delta in
                product(GROUPS, ['CD4','CD8'], TARGETS,
                        ['exact','nearest_0.1_pp','nearest_1_pp'], ['0','1','2','5'])}
    require(len(gaps)==len(d)==360 and set(gaps)==expected, 'Incomplete gap grid')
    require(len(transfers)==len(b)==720 and
            set(transfers)=={(*k, s) for k in expected for s in ('navios','lx')}, 'Incomplete transfer grid')
    result = []
    for r in b:
        h = gaps[key(r)]
        n, m, s, same, opp, nav, lx, neither = [int(h[c]) for c in
            'all_pairs measured_above sign_among_measured guaranteed both_claim_opposite navios_claim_only lx_claim_only neither_claims'.split()]
        total, abstain, above, short, rev, ties = [int(r[c]) for c in
            'claims abstentions agree_above agree_not_above other_reversals other_ties'.split()]
        size = SIZES[r['group']]
        require(size==int(h['donors'])==int(r['donors']) and size*(size-1)//2==n==int(r['all_pairs']), 'Pair denominator')
        require(r['other']==('navios' if r['source']=='lx' else 'lx'), 'Other instrument')
        require(same+opp+nav+lx+neither==n and 0<=same<=s<=m<=n and
                int(h['sign_only_in_measured'])==s-same and int(h['not_even_sign_in_measured'])==m-s,
                'Inconsistent gap accounting')
        only = nav if r['source']=='navios' else lx
        # Common same-direction claims must agree above delta in the other record.
        # Opposing forced claims must be among measured reversals in the other record.
        hit, opposite = above-same, rev-opp
        require(min(hit, opposite, short, ties, same, opp, abstain, only)>=0 and
                only==hit+short+opposite+ties and total==same+opp+only and
                total+abstain==n and above+short==int(r['agree_direction']), 'Transfer accounting')
        row = {k:r[k] for k in 'group role parent marker_A marker_B donors all_pairs precision delta_pp source other'.split()}
        row.update(claims=total, abstentions=abstain, agree_above=above,
                   agree_above_per_claim_pct=pct(above,total), agree_above_per_pair_pct=pct(above,n),
                   both_force_same=same, both_force_opposite=opp, source_alone_forces=only,
                   source_alone_agree_above=hit, source_alone_agree_at_most=short,
                   source_alone_reverse=opposite, source_alone_tie=ties,
                   agree_above_among_source_alone_pct=pct(hit,only),
                   both_decisive=same+opp, opposite_among_both_decisive_pct=pct(opp,same+opp))
        result.append(row)
    return gaps, result

def draw(gaps, result, out):
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    mpl.rcParams.update({'font.sans-serif':['DejaVu Sans'], 'font.family':'sans-serif',
                         'pdf.fonttype':42, 'pdf.compression':8})
    ink,muted,teal,blue,red = '#172F42','#486073','#00766F','#426AA3','#B64020'
    mist,slate,amber,line = '#CBD7E1','#7B94A5','#E5AB43','#D2DEE6'
    w,h = 518,533
    fig=plt.figure(figsize=(w/72,h/72), facecolor='white')
    ax=fig.add_axes([0,0,1,1], xlim=(0,w), ylim=(h,0))
    ax.axis('off')
    def text(x,y,txt,sz=8.5,color=ink,bold=False,align='left'):
        ax.text(x,y,txt,ha=align,va='center',fontsize=sz,color=color,
                weight='bold' if bold else 'normal',linespacing=1.05)
    def rule(y,x=4):
        ax.plot([x,w-5],[y,y],color=line,lw=.58)
    def panel(y,letter,title,desc):
        text(4,y,letter,11,teal,True)
        text(21,y,title,10.25,ink,True)
        text(4,y+15,desc,8.3,muted)
    def column(x,y,name,color=None):
        if color:
            ax.add_patch(Rectangle((x-11,y-8.5),22,2.6,color=color,lw=0))
        text(x,y+1,name,7.65,ink,True,'center')
    def bar(y,values,colors,den,x,x2,cols):
        for value,c,tx in zip(values,colors,cols):
            width=value*(x2-x)/den
            if value: ax.add_patch(Rectangle((x,y-4.6),width,9.2,color=c,lw=0))
            x+=width
            text(tx,y,f'{value:,}',8.45,ink,False,'center')
    def gap(p,ab,delta):
        return gaps['R2',p,*ab,'exact',str(delta)]
    panel(10,'A','What do the separate counts establish for large measured differences?',
          'R2, CD8 cells. Each bar includes pairs with a measured gap >5 pp in the same direction on both instruments.')
    xs=[330,382,436,492]
    ca=[teal,blue,mist]
    text(4,47,'Marker pair',8,muted,True)
    text(86,47,'Number of qualifying pairs',8,muted)
    for x,n,c in zip(xs,['Gap >5','Sign only','No order','Total'],ca+[None]):column(x,46,n,c)
    rule(55)
    for j,ab in enumerate(TARGETS):
        y=67+17*j
        q=gap('CD8',ab,5)
        vals=[int(q[f]) for f in ['guaranteed','sign_only_in_measured','not_even_sign_in_measured']]
        text(4,y,'/'.join(ab).replace('PD1','PD-1'))
        bar(y,vals,ca,1000,86,301,xs)
        text(xs[-1],y,f'{sum(vals):,}',8.5,ink,True,'center')
    rule(114)
    panel(130,'B','When both instruments establish a difference, can the directions conflict?',
          'R2, CD4 CD27/CD28. Each row includes all 1,326 donor pairs. A cutoff of 0 pp tests direction alone.')
    cb=[teal,red,slate,mist]
    text(4,167,'Cutoff',8,muted,True)
    text(86,167,'Number of eligible pairs',8,muted)
    for x,n,c in zip(xs,['Same','Opposite','One only','Neither'],cb):column(x,166,n,c)
    rule(175)
    for j,delta in enumerate([0,1,2,5]):
        y=187+17*j
        q=gap('CD4',TARGETS[0],delta)
        vals=[int(q['guaranteed']),int(q['both_claim_opposite']),int(q['navios_claim_only'])+int(q['lx_claim_only']),int(q['neither_claims'])]
        text(4,y,'>'+str(delta)+' pp')
        bar(y,vals,cb,1326,86,301,xs)
    rule(251)
    panel(267,'C','How often does the other instrument confirm a gap above 5 pp?',
          'CD8 CD57/CD27. Each bar counts all pairs for which the source instrument forces a gap >5 pp.')
    cc=[teal,blue,amber,red]
    xx=[290,344,397,449,496]
    for x,n,c in zip(xx,['Both force','Extra >5','Sign only','Reversed','Total'],cc+[None]):column(x,303,n,c)
    text(4,304,'Group',8,muted,True)
    text(77,304,'Source',8,muted,True)
    text(125,304,'Source decisions',8,muted)
    rule(312)
    selected={(r['group'],r['source']):r for r in result if r['parent']=='CD8' and r['marker_A']=='CD57'
              and r['marker_B']=='CD27' and r['precision']=='exact' and r['delta_pp']=='5'}
    for k,(gr,lab) in enumerate(zip(GROUPS,['FORT','R1 train','R1 validation','R1 test','R2'])):
        y=322+34*k
        text(4,y+7,lab,8.2,ink,gr=='R2')
        for i,src in enumerate(('navios','lx')):
            t=y+i*14
            r=selected[(gr,src)]
            vals=[r[n] for n in ['both_force_same','source_alone_agree_above','source_alone_agree_at_most','source_alone_reverse']]
            require(r['source_alone_tie']==r['both_force_opposite']==0 and sum(vals)==r['claims'],'Additional categories needed in C')
            text(77,t,'LX' if i else 'Navios',8.2)
            bar(t,vals,cc,140,125,261,xx)
            text(xx[-1],t,str(sum(vals)),8.5,ink,True,'center')
        rule(y+24)
    text(4,493,'Both force',8.1,teal,True)
    text(55,493,'Both sets of counts establish a gap >5 pp in the same direction.',8.1,muted)
    text(4,505,'Extra >5',8.1,blue,True)
    text(55,505,'Only the source establishes the gap, but the other measured gap also exceeds 5 pp in that direction.',8.1,muted)
    text(4,524,'Exact counts   /   Secondary and exploratory analyses   /   pp = percentage points   /   LX = CytoFLEX LX',8,muted)
    fig.savefig(out/'fig2_records.pdf',metadata={'CreationDate':None,'ModDate':None,
             'Title':'What separate marker counts establish across paired instrument records'})
    plt.close(fig)

def make_tables(gaps,results,root):
    precision=[]
    transfer=[]
    with ZipFile(root/'resources'/'Cytometry_Stage2A_followup_Stage2B_aggregates.zip') as z:
        with z.open('influence/R2_influence.csv') as f:
            inc={(r['parent'],r['marker_B'],r['source']):r for r in csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig'))
                 if r['delta_pp']=='5' and r['subset']=='all'}
    for p in ['CD8','CD4']:
        if p=='CD4':
            precision.append(r'\addlinespace')
            transfer.append(r'\addlinespace')
        for j,(a,b) in enumerate(TARGETS):
            def get(delta,prec='exact'):
                return gaps['R2',p,a,b,prec,str(delta)]
            end=[r'\ct{}',r'\dc{}',r'\dpd{}'][j]
            counts=[int(get(k,prec)['guaranteed']) for k in (0,5) for prec in ('exact','nearest_0.1_pp','nearest_1_pp')]
            precision.append(' & '.join([p if j==0 else '',end]+[f'{y:,}' for y in counts])+r' \\')
            for src in ('navios','lx'):
                row=inc[p,b,src]
                k,yes,small,rev,ties=map(int,[row[u] for u in ('claims','agree_above','agree_not_above','other_reversals','other_ties')])
                require(not ties and k==yes+small+rev,'R2 classification')
                allowed=int(row['loo_no_claims'])
                if k:
                    r=f"{float(row['loo_min_above_of_claims_pct']):.2f}--{float(row['loo_max_above_of_claims_pct']):.2f}"
                    rate=f'{100*yes/k:.2f}'
                else:
                    r=rate='---'
                items=[p if src=='navios' and j==0 else '',end if src=='navios' else '',
                       'Navios' if src=='navios' else 'LX',str(k),str(yes),str(small),str(rev),rate,r,str(allowed)]
                transfer.append(' & '.join(items)+r' \\')
    for name,rows in [('rounding',precision),('transfer',transfer)]:
        (root/'tables'/(name+'.tex')).write_text('\n'.join(rows)+'\n',encoding='utf-8')
if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]
    gaps,rows=build(root/'resources'/'Cytometry_Part_A_stage2A_aggregates.zip')
    draw(gaps,rows,root/'figures')
    make_tables(gaps,rows,root)
    print('Checked',len(rows),'transfer comparisons and regenerated Figure 2 plus both R2 sensitivity tables.')
