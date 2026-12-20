"""Redraw Figures 2 and 3 directly from the Stage 3B aggregate result tables."""
import argparse
import csv
import io
from pathlib import Path
from zipfile import ZipFile
from print_style import page, text, rule, point, block, signed, export
from print_style import INK, MUTED, GRID, ZERO, TEAL, RUST, WASH

GROUPS = (("FORT","FORT"), ("R1_train","R1 training"), ("R1_validation","R1 validation"),
          ("R1_test","R1 test"), ("R2","R2"))
CREDIT = ("Exploratory analysis of paired first visits. Derived from Glehr and Hutchinson, "
          "Cross-platform cytometry benchmark data, Zenodo 10.5281/zenodo.17094078.")


def read_rows(source, name):
    if source.is_dir():
        data = (source/name).read_bytes()
    else:
        with ZipFile(source) as archive:
            data = archive.read(name)
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def fig2(source, out, extra):
    rows = read_rows(source,"recovery.csv")
    lookup = {(r["group"],int(r["delta_pp"]),r["method"]):r for r in rows if
              (r["parent"],r["shared"],r["quadrant"])==("CD8","CD27","-+")}
    f,a=page(257)
    # The first column of counts is the denominator. The four procedures
    # then use the same reference pairs within a row.
    cols={"M0":148,"M1":204,"M2":256,"M3":314}
    headings={"M0":("Marginal","counts"), "M1":("Equal","thresholds"),
              "M2":("Nested","gates"), "M3":("Identical","membership")}
    text(a,3,27,"Group",9.3,bold=True)
    text(a,94,22,"Reference",8.95,"center",INK,True)
    text(a,94,33,"pairs",8.95,"center",INK,True)
    text(a,236,7,"Comparisons resolved",9.55,"center",INK,True)
    text(a,430,7,"Recovery rate (%)",9.55,"center",INK,True)
    rule(a,123,15,348,15,ZERO,.8)
    rule(a,359,15,502,15,ZERO,.8)
    for name,xpos in cols.items():
        for k,word in enumerate(headings[name]):
            text(a,xpos,22+11*k,word,8.95,"center",TEAL if name=="M2" else INK,True)
    point(a,371,27,"o","white",6.4,MUTED,1.35)
    text(a,378,27,"Marginal",9,color=MUTED,bold=True)
    point(a,440,27,"D",TEAL,6)
    text(a,448,27,"Nested",9,color=TEAL,bold=True)
    rule(a,2,41,502,41,INK,1)

    def x(v):
        return 364 + float(v)*(122/60)
    for idx,(delta,title) in enumerate([(0,"Strict donor ordering"),(2,"Difference greater than 2 percentage points")]):
        header=51+100*idx
        block(a,2,header-8.9,500,17.8,WASH)
        text(a,5,header,"AB"[idx],10.7,color=TEAL,bold=True)
        text(a,22,header,title,9.75,bold=True)
        for step in range(0,61,10):
            rule(a,x(step),header+9,x(step),header+89,GRID if step else ZERO,.75 if step else 1)
        for j,(g,name) in enumerate(GROUPS):
            y=header+17.6+15.9*j
            e={k:lookup[g,delta,k] for k in cols}
            text(a,3,y,name,9.25)
            text(a,94,y,f"{int(e['M2']['measured_common']):,}",9.5,"center",MUTED)
            for key,pos in cols.items():
                text(a,pos,y,e[key]["decisions"],9.5,"center",TEAL if key=="M2" else INK,key=="M2")
            lo,hi=(float(e[m]["retained_pct"]) for m in ("M0","M2"))
            rule(a,x(lo),y,x(hi),y,"#54878C",1.9,3)
            point(a,x(lo),y,"o","white",6.4,MUTED,1.35)
            point(a,x(hi),y,"D",TEAL,6.1)
            label=text(a,x(hi)+7,y,f"{hi:.1f}",9.65,"left",TEAL,True)
            label.set_bbox(dict(facecolor="white",edgecolor="none",pad=.4))
    for step in range(0,61,10):
        text(a,x(step),249,step,9.15,"center",MUTED)
    export(f,out/"fig2","Recovery of CD28−CD57+ donor orderings in CD8+ T cells using CD27",CREDIT,extra)


def fig3(source,out,extra):
    rows = read_rows(source,"quadrant_pairs.csv")
    lookup = {(r["parent"],r["group"]):r for r in rows if
              (r["method"],r["shared"],r["delta_pp"],r["first"],r["second"])==
              ("M2","CD27","0","-+","++")}
    f,a=page(265)
    text(a,2,27,"Parent",9.25,bold=True)
    text(a,44,27,"Group",9.25,bold=True)
    text(a,126,21,"Eligible",8.95,"center",INK,True)
    text(a,126,32,"pairs",8.95,"center",INK,True)
    for start,letter,heading in [(154,"A","Recovery gap with nested gates"),(367,"B","Change in gap")]:
        text(a,start,8,letter,10.85,color=TEAL,bold=True)
        text(a,start+14,8,heading,9.55,bold=True)
    for xloc,s in [(194,"← CD28⁺CD57⁺"),(282,"CD28⁻CD57⁺ →")]:
        text(a,xloc,23,"Higher for",8.85,"center",MUTED)
        text(a,xloc,35,s,8.85,"center",INK,True)
    text(a,433,23,"Nested gates minus",8.9,"center",MUTED)
    text(a,433,35,"marginal counts",8.9,"center",MUTED)
    rule(a,2,46,502,46,INK,1.05)

    def gap(v):
        return 238+float(v)*.81

    def change(v):
        return 372+float(v)*1.68
    for ticks,loc in [(range(-100,101,50),gap),(range(0,51,10),change)]:
        for val in ticks:
            xx=loc(val)
            rule(a,xx,50,xx,225,ZERO if val==0 else GRID,1.25 if val==0 else .75)
            text(a,xx,235,str(val).replace("-","−"),9.1,"center",MUTED)
    rule(a,2,137.5,502,137.5,"#9BAEB8",.95)
    for idx,(parent,col,tint) in enumerate([("CD8",TEAL,"#E3F1F0"),("CD4",RUST,"#F8EDE5")]):
        first=59.5+91*idx
        block(a,2,first-9,36,83,tint)
        text(a,20,first+32.5,parent+"⁺",9.5,"center",col,True)
        for j,(group,name) in enumerate(GROUPS):
            r=lookup[parent,group]
            y=first+j*16.25
            text(a,44,y,name,9.25)
            text(a,126,y,f"{int(r['measured_both']):,}",9.5,"center",MUTED)
            v=float(r["paired_difference_pp"])
            l,h=(float(r[f"loo_difference_{k}_pp"]) for k in ("min","max"))
            assert -100<=l<=h<=100 and -100<=v<=100
            rule(a,gap(l),y+2.75,gap(h),y+2.75,col,1.5,4)
            for lim in (l,h):
                rule(a,gap(lim),y+.65,gap(lim),y+4.85,col,1.15,4)
            point(a,gap(v),y-3.0,"v",col,6.3)
            text(a,357,y,signed(v),9.4,"right",col,True)
            gain=float(r["paired_gain_vs_M0_pp"])
            assert 0<=gain<=50
            block(a,change(0),y-4.1,change(gain)-change(0),8.2,col,4)
            text(a,501,y,signed(gain),9.4,"right",col,True)
    text(a,238,254,"Gap (percentage points)",9.35,"center",MUTED)
    text(a,431,254,"Change (percentage points)",9.35,"center",MUTED)
    export(f,out/"fig3","Paired recovery gaps in CD8+ and CD4+ T cells",CREDIT,extra)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path,help="Stage 3B aggregate ZIP or directory containing its CSVs")
    parser.add_argument("--out",type=Path,default=Path("."))
    parser.add_argument("--extra",action="store_true",help="Also render SVG, 600 dpi PNG and 1200 dpi TIFF")
    args=parser.parse_args()
    fig2(args.source,args.out,args.extra)
    fig3(args.source,args.out,args.extra)
