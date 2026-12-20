"""Render Tables S1--S8 of the version 4.7 supplement from the three aggregate archives.
Run in any directory with Python 3.10+. Outputs TeX to standard output.
"""
from pathlib import Path
import csv, io
from zipfile import ZipFile
root=Path(__file__).resolve().parents[1]/'results'
def collect(source,name):
    with ZipFile(root/f'Cytometry_Stage3{source}_aggregates.zip') as f:
        return list(csv.DictReader(io.TextIOWrapper(f.open(name+'.csv'),encoding='utf-8-sig')))
geom=collect('B','geometry')
recovery=collect('B','recovery')
quad=collect('B','quadrant_pairs')
groups=['FORT','R1_train','R1_validation','R1_test','R2']
names=['FORT','R1 training','R1 validation','R1 test','R2']
def head(title,cols,heads,key):
    print(r'\begin{table}[!htbp]')
    print(r'\caption{'+title+r'}\label{tab:'+key+'}')
    print(r'\begin{tabular*}{\textwidth}{@{\extracolsep\fill}'+cols+'@{}}')
    print(r'\toprule')
    print(' & '.join([r'\textbf{'+h+'}' for h in heads])+r'\\')
    print(r'\midrule')
def row(*vals):
    print(' & '.join(str(x) for x in vals)+r'\\')
def foot(note):
    print(r'\bottomrule'+'\n'+r'\end{tabular*}')
    print(r'\begin{tablenotes}\item[] '+note+r'\end{tablenotes}')
    print(r'\end{table}'+'\n')
def rate(r,s):
    if not r[s]:
        return '---'
    fmt = f"{float(r[s]):.2f}"
    return '$' + fmt + '$' if fmt.startswith('-') else fmt
def rates(r):
    vals=[rate(r,x) for x in ('loo_difference_min_pp','loo_difference_max_pp')]
    if vals[0]=='---':return '---'
    return ' to '.join(vals)
def find(g,parent,d,shared="CD27"):
    return next(r for r in quad if r['group']==g and r['parent']==parent and r['shared']==shared and
                r['first']=='-+' and r['second']=='++' and r['method']=='M2' and int(r['delta_pp'])==d)
head('Gate geometry by parent population, shared marker and instrument.','lllrrrr',
     ['Parent','Shared marker','Instrument','Acquisitions','Equal thresholds','Distinct, equal','Distinct, unequal'],'gates')
for p in ('CD8','CD4'):
    for shared in ('CD27','CD57'):
        for inst in ('navios','lx'):
            records=[r for r in geom if r['instrument']==inst and r['parent']==p and r['shared']==shared]
            row(p+'$^{+}$',shared,'Navios' if inst=='navios' else 'CytoFLEX LX',
                *(sum(int(r[k]) for r in records) for k in ['records','equal_cut','nested_cut_equal_totals','nested_cut_unequal_totals']))
foot('The last two columns count acquisitions with different gate thresholds and equal or unequal positive counts for the shared marker, respectively. Each acquisition contributes to both parent populations and both shared markers. All gate comparisons supported nesting.')
head(r'Donor comparisons resolved by the nested-gate method at $\delta=0$~pp.',
     'lllrrrrr',['Parent','Target markers','Status',*names],'grid')
for p in ('CD8','CD4'):
    for shared in ('CD27','CD57'):
        for i,sign in enumerate(['-+','++','+-','--']):
            vals=[]
            for g in groups:
                r=next(r for r in recovery if r['group']==g and r['method']=='M2' and r['shared']==shared
                     and r['quadrant']==sign and r['parent']==p and r['delta_pp']=='0')
                vals.append(r['decisions']+'/'+r['measured_common'])
            row(p+'$^{+}$' if not i else '',('CD28/CD57' if shared=='CD27' else 'CD27/PD-1') if not i else '', '$'+sign+'$', *vals)
        if p!='CD4' or shared!='CD57':print(r'\addlinespace')
foot(r'Each entry gives the number of correctly resolved comparisons divided by the number of donor pairs with a reference ordering for that quadrant. The two symbols give gate-defined status in the stated marker order. CD27 is the shared marker for CD28/CD57 and CD57 for CD27/PD-1. Each quadrant has its own denominator. The paired comparisons in Tables~\ref{tab:cuts} and~\ref{tab:parent} require reference orderings for both quadrants.')
head(r'Paired recovery rates in CD8$^{+}$ T cells at decision thresholds of 1, 2 and 5~pp.','lrrrrrrrrr',
    ['Group',r'$\delta$',r'\shortstack{Eligible\\pairs}','Both',r'CD28$^{-}$ only',r'CD28$^{+}$ only','Neither',r'\shortstack{Nested-gate\\gap}','Change',r'\shortstack{Deletion\\range}'],'cuts')
for g,l in zip(groups,names):
    for d in [1,2,5]:
        r=find(g,'CD8',d)
        row(l if d==1 else '',d,*(r[t] for t in ('measured_both','both','first_only','second_only','neither')),rate(r,'paired_difference_pp'),rate(r,'paired_gain_vs_M0_pp'),rates(r))
    if g!=groups[-1]:print(r'\addlinespace')
foot(r'Eligible pairs have reference orderings for both CD28$^{-}$CD57$^{+}$ and CD28$^{+}$CD57$^{+}$ at the indicated threshold. The next four columns count pairs for which the nested-gate method resolved both comparisons, only one or neither. The gap is the CD28$^{-}$ recovery rate minus the CD28$^{+}$ recovery rate on these pairs. Change is this gap minus the gap from marginal counts alone. The deletion range spans the gaps after removing one donor at a time. The threshold $\delta$, gaps, changes and ranges are in percentage points (pp).')
head(r'Paired recovery rates in CD4$^{+}$ T cells at $\delta=0$~pp.','lrrrrrrrr',
    ['Group',r'\shortstack{Eligible\\pairs}','Both',r'CD28$^{-}$ only',r'CD28$^{+}$ only','Neither',r'\shortstack{Nested-gate\\gap}','Change',r'\shortstack{Deletion\\range}'],'parent')
for g,l in zip(groups,names):
    r=find(g,'CD4',0)
    row(l,*(r[t] for t in ('measured_both','both','first_only','second_only','neither')),rate(r,'paired_difference_pp'),rate(r,'paired_gain_vs_M0_pp'),rates(r))
foot(r'Eligible pairs have reference orderings for both CD57$^{+}$ phenotypes in CD4$^{+}$ T cells. Column definitions and units follow Table~\ref{tab:cuts}. A negative gap means a higher recovery rate for CD28$^{+}$CD57$^{+}$. A positive change means the gap shifted toward CD28$^{-}$CD57$^{+}$ when the nested-gate method replaced marginal counts alone.')
print(r'''\section{Sensitivity to the gate constraint and to donor removal}
\label{sec:sensitivity}
\subsection*{When does a comparison become unresolved?}
For donor $i$ on a given instrument, an excess disagreement allowance $\rho\in[0,1]$ gives $k_i=\lfloor\rho N_i/2\rfloor$. Suppose the bounds resolve a comparison in favor of donor $i$ over donor $j$ at $\rho=0$. Define $\alpha_i=L_{*,i}-L_{F,i}$ and $\beta_j=U_{F,j}-U_{*,j}$. The smallest feasible difference ($i$ minus $j$, in pp) on this instrument is
\begin{equation}
 g_{ij}(\rho)=100\left[
 \frac{L_{*,i}-\min(\alpha_i,k_i)}{N_i}
 -\frac{U_{*,j}+\min(\beta_j,k_j)}{N_j}
 \right].
\end{equation}
The difference $g_{ij}$ is nonincreasing in $\rho$ and can change only at $2h/N_i$ or $2h/N_j$ for nonnegative integers $h$. For each comparison resolved at $\rho=0$ but unresolved using marginal counts alone, we found the smallest allowance $\rho_{\mathrm{loss}}$ for which $g_{ij}(\rho)\leq\delta$ on \emph{either} instrument. We compared integer cross-products. Comparisons resolved by marginal counts alone remain resolved for all allowances. Table~\ref{tab:cap} uses $\delta=0$~pp.
''')
head(r'Comparisons resolved for CD28$^{-}$CD57$^{+}$ in CD8$^{+}$ T cells as the excess disagreement allowance increases.',
     'lrrrrrrrr',['Group','Marginal counts',r'0\%',r'0.5\%',r'1\%',r'2\%',r'5\%',r'10\%',r'Median $\rho_{\mathrm{loss}}$'],'cap')
for g,l in zip(groups,names):
    data=[r for r in collect('A',g+'_results') if r['parent']=='CD8' and r['endpoint']=='CD28- CD57+' and r['delta_pp']=='0']
    base=next(r['decisions'] for r in data if r['method']=='margins')
    by={float(r['excess_disagreement_pct']):r for r in data if r['method']=='cap'}
    row(l,base,*(by[t]['decisions'] for t in (0,.5,1,2,5,10)), rate(by[0],'median_failure_pct_added')+r'\%')
foot(r'The first numeric column uses marginal counts alone. Percentage headings give the allowance $\rho$ as a fraction of parent events, with zero imposing nesting. Entries under these headings are counts of resolved comparisons. The last column gives the median allowance at which the additional comparisons resolved under nesting became unresolved. We considered all relevant allowances up to 100\%.')
print(r'''\subsection*{A conservative bound for deleting several donors}
For CD8$^{+}$ T cells at $\delta=0$~pp, let $M_{\cap}$ be the number of eligible pairs with reference orderings for both CD57$^{+}$ phenotypes. For each phenotype, count how many additional comparisons the nested-gate method resolves over marginal counts alone. Let $G$ be the additional count for CD28$^{-}$CD57$^{+}$ minus that for CD28$^{+}$CD57$^{+}$. The change in the paired recovery gap is $100G/M_{\cap}$~pp. The nested-gate interval lies within the marginal interval, so each pair adds zero or one resolved comparison per phenotype and contributes at most one in absolute value to $G$.

With decisions held fixed, deleting $h$ of $n$ donors removes at most
\begin{equation}
 B_n(h)=\binom{n}{2}-\binom{n-h}{2}=\frac{h(2n-h-1)}{2}
\end{equation}
pairs. Thus $G_{\mathrm{remaining}}\geq G-B_n(h)$. If $G>B_n(h)$, at least one pair remains with reference orderings for both quadrants and the change in gap remains positive. This calculation requires no assumption of independence between pairs.

In R2, the nested-gate method resolved 591 versus 14 comparisons on the same 1,125 eligible pairs. With marginal counts alone, the corresponding counts were 37 and 10. The difference increased by $(591-37)-(14-10)=554-4=550$. Removing any 12 of 52 donors eliminates at most $B_{52}(12)=546$ pairs. The increase therefore remains positive, with $G_{\mathrm{remaining}}\geq4$ (Table~\ref{tab:deletion}). This post hoc bound guarantees only the sign of the change. It gives no estimate of its typical magnitude or sampling uncertainty.

''')
head('A sufficient condition for a positive change in the paired recovery gap after donor deletions.',
     'lrrrrrr',['Group','Donors',r'Added CD28$^{-}$',r'Added CD28$^{+}$','$G$','$h$',r'\shortstack{Lower bound on\\remaining $G$}'],'deletion')
for g,l,n in zip(groups,names,[14,50,50,53,52]):
    r=find(g,'CD8',0)
    x,y=int(r['first_net_vs_M0']),int(r['second_net_vs_M0'])
    bound=lambda j:j*(2*n-j-1)//2
    h=max(j for j in range(n) if bound(j)<x-y)
    row(l,n,x,y,x-y,h,x-y-bound(h))
foot(r'Added counts compare the nested-gate method with marginal counts alone for the two CD57$^{+}$ phenotypes in CD8$^{+}$ T cells at $\delta=0$~pp. The largest number of deletions satisfying $G>B_n(h)$ is $h$. Larger deletions may also preserve the sign. The calculation uses aggregate counts without searching donor subsets.')

print(r'''\subsection*{Comparison with the observed-disagreement benchmark}
All pairs of gates for the shared marker selected nested sets. The observed disagreement was therefore $|b-d|$ in each acquisition. Using this value as an upper bound gives the same feasible counts as enforcing nesting. Table~\ref{tab:benchmarks} compares the two procedures for the phenotype in Figure~2. With nonnested gates, the observed disagreement would exceed $|b-d|$, so the equivalence would no longer follow.
''')
benchmarks = {(r['group'], int(r['delta_pp'])): r for r in collect('B', 'method_pairs')
              if (r['parent'], r['shared'], r['quadrant'], r['left'], r['right']) ==
              ('CD8', 'CD27', '-+', 'M2', 'M4')}
head(r'Comparisons resolved for CD28$^{-}$CD57$^{+}$ in CD8$^{+}$ T cells using three methods and two event-level benchmarks.',
     'lrrrrrrrrr', ['Group', r'$\delta$', 'All pairs', r'\shortstack{Eligible\\pairs}', 'M0', 'M1',
                      'M2', 'M3', 'M4', r'\shortstack{M2 vs M4\\differences}'], 'benchmarks')
for delta in (0, 2):
    if delta:
        print(r'\addlinespace')
    for group, label in zip(groups,names):
        r = benchmarks[group, delta]
        counts = {v['method']:v['decisions'] for v in recovery if
                  (v['group'],v['parent'],v['shared'],v['quadrant'],int(v['delta_pp'])) ==
                  (group,'CD8','CD27','-+',delta)}
        differences = sum(int(r[key]) for key in ('left_only', 'right_only', 'both_opposite'))
        row(label, delta, r['eligible'], r['measured_common'], *(counts['M'+str(i)] for i in range(5)), differences)
foot(r'Eligible pairs have a reference ordering for this phenotype at threshold $\delta$ (pp). M0 uses marginal counts, M1 equal thresholds and M2 nested gates. M3 uses identical event membership and M4 the observed disagreement as an upper bound. Each column M0--M4 counts correctly resolved comparisons. The last column counts pairs on which M2 and M4 disagreed on the direction or only one resolved the comparison, among all pairs.')

# Display the descriptive summaries. No donor records or event arrays are needed.
def display_posthoc():
    with ZipFile(root/'Cytometry_StageB_aggregates.zip') as z:
        def read(name, keys=('group','parent','instrument')):
            with z.open(name+'.csv') as f:
                return {tuple(r[k] for k in keys):r for r in
                        csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig'))}
        comp=read('composition')
        paired=read('paired_contrasts')
        sep=read('pair_separation',('group','parent','instrument','phenotype'))
    print(r'''\newpage
\section{CD28 expression and absolute differences between donors}
\label{sec:composition}
For each donor and instrument, we calculated the CD28$^{-}$ fraction of CD57$^{+}$ cells within each parent population. All donors had CD57$^{+}$ cells in both populations. For donor comparisons the denominator was the entire CD8$^{+}$ or CD4$^{+}$ population.

For each eligible pair in Figure~3, we compared the two absolute measured differences on each instrument. To describe the original intervals, we put the donor with the higher measured frequency first for each phenotype. For an interval $[a,b]$ in the original donor order, the resulting lower endpoint is $a$ if the first donor measured higher and $-b$ otherwise. A positive endpoint on both instruments corresponds to a resolved comparison at $\delta=0$. The measured values played no part in constructing the intervals.

\begin{table}[!htbp]
\caption{Composition of the CD57$^{+}$ population and comparisons on the same donor pairs within each parent population.}\label{tab:composition}
\begin{tabular*}{\textwidth}{@{\extracolsep\fill}llrrrrrrrr@{}}
\toprule
& & & &\multicolumn{2}{c}{\textbf{Absolute difference}} & &\multicolumn{2}{c}{\textbf{Lower endpoint}} &\\
\cmidrule(lr){5-6}\cmidrule(lr){8-9}
\textbf{Group} & \textbf{Instrument} & \textbf{\shortstack{CD28$^{-}$\\share (\%)}} & \textbf{\shortstack{Eligible\\pairs}} & \textbf{CD28$^{-}$} & \textbf{CD28$^{+}$} & \textbf{\shortstack{Half-\\width}} & \textbf{CD28$^{-}$} & \textbf{CD28$^{+}$} & \textbf{\shortstack{Larger for\\CD28$^{-}$}}\\
\midrule''')
    def num(v):
        x=float(v)
        return f'${x:.3f}$'
    for p in ('CD8','CD4'):
        if p=='CD4':
            print(r'\midrule')
        print(r'\multicolumn{10}{l}{\textbf{'+p+r'$^{+}$ T cells}}\\')
        for g,label in zip(groups,names):
            for inst,tag in (('navios','Navios'),('lx','LX')):
                k=(g,p,inst)
                c,pr=comp[k],paired[k]
                r=[sep[k+(s,)] for s in ('CD28neg_CD57pos','CD28pos_CD57pos')]
                row(label if inst=='navios' else '',tag,
                    format(float(c['CD28neg_among_CD57pos_pct_median']),'.1f'),
                    format(int(pr['eligible_pairs']),','),
                    *(num(a['abs_reference_diff_pp_median']) for a in r),
                    num(r[0]['diff_half_width_pp_median']),
                    *(num(a['oriented_lower_bound_pp_median']) for a in r),
                    format(int(pr['larger_neg']),','))
    foot(r'LX denotes CytoFLEX LX. Share is the median percentage of CD28$^{-}$ cells among CD57$^{+}$ cells across all donors. Differences, half-widths and lower endpoints are medians over eligible pairs, in percentage points. The nested-gate interval for a donor difference has the same half-width for both phenotypes within a pair. The last column counts pairs with a larger absolute measured difference for CD28$^{-}$CD57$^{+}$ cells. There were no ties. The two phenotype columns summarize each distribution separately, so their medians need not have the same ordering as a majority of the paired differences.')
    r=find('R1_test','CD4',0)
    n=int(r['measured_both'])
    only=int(r['second_only'])
    larger=[int(paired['R1_test','CD4',inst]['larger_neg']) for inst in ('navios','lx')]
    print(r'''\subsection*{When only the phenotype with the smaller measured difference is resolved}
In the R1 test group, Table~\ref{tab:parent} shows that nested gates resolved only the CD28$^{+}$CD57$^{+}$ comparison in ''',end='')
    print(f'{only} of the {n:,} eligible pairs in CD4'+r'$^{+}$ T cells. On Navios, the CD28$^{-}$CD57$^{+}$ difference was larger in '+str(larger[0])+r' pairs (Table~\ref{tab:composition}). The two sets must overlap in at least')
    print(r'\begin{equation*}')
    print(r' \max\{0,'+str(only)+'+'+str(larger[0])+'-'+str(n)+r'\}='+str(max(0,only+larger[0]-n))+r'\quad\text{pairs}.')
    print(r'\end{equation*}')
    print('For CytoFLEX LX, the corresponding lower bound is '+f'${only}+{larger[1]}-{n}={max(0,only+larger[1]-n)}$'+r' pairs. These post hoc bounds compare each instrument separately with a decision that required agreement on both. The aggregate counts do not identify the exact intersections or which instrument prevented resolution. The two bounds cannot be added.')
display_posthoc()
