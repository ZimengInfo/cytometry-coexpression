"""Generate Figure 1 from the same two artificial count tables as the worked example."""
import argparse
from pathlib import Path
import sys
from print_style import page, rule, text, block, export, INK, MUTED, GRID, ZERO, TEAL, PALE

# The mathematical worked example supplies the exact same artificial inputs.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from worked_example import X, Y
from core import interval


def table_cells(t):
    n,b,d,x,y,u,v = t
    return ((x,b-x,u,d-u), (y,n-b-y,v,n-d-v))


def differences():
    assert X[0] == Y[0] == 100
    lx,ux = interval(*X,k=0)
    ly,uy = interval(*Y,k=0)
    s = sum(X[-2:])-sum(Y[-2:])
    return ((lx-uy,ux-ly), (s-ux+ly,s-lx+uy))


def plot(out, extra):
    f,a = page(222)
    for x,letter,heading,end in [(3,"A","Archived quadrant counts",235),
                                 (253,"B","Difference between donors",502)]:
        text(a,x,11,letter,11.5,color=TEAL,bold=True)
        text(a,x+16,11,heading,10.6,bold=True)
        rule(a,x,22,end,22,INK,1.1)

    # Each column pair represents one of the two reported plots.
    centers=(84,124,174,214)
    for x,m in [(104,"CD28"),(194,"CD57")]:
        text(a,x,35,m,10.5,"center",bold=True)
        for xx,sign in [(x-20,"+"),(x+20,"−")]:
            text(a,xx,50,sign,11.5,"center",MUTED,True)
    for name,t,y in [("X",X,69),("Y",Y,145)]:
        text(a,9,y+12,name,11.5,"center",INK,True)
        for row,values in enumerate(table_cells(t)):
            yc=y+24*row
            text(a,59,yc,("CD27⁺","CD27⁻")[row],9.8,"right",MUTED)
            for xx,n in zip(centers,values):
                block(a,xx-19.5,yc-11.5,39,23,("#DBECEC",PALE)[row])
                text(a,xx,yc,n,10.7,"center",INK,True)
        text(a,10,y+47,"CD27⁺ total",9.4,color=MUTED)
        for xx,v in zip((104,194),t[1:3]):
            text(a,xx,y+47,v,10,"center",TEAL,True)
    rule(a,3,126,235,126,GRID,0.85)
    text(a,119,213,"100 parent events per donor",9.2,"center",MUTED)

    # The two intervals have the same width. The vertical rule marks zero.
    def x(val):
        return 272 + (val+5)*10.6
    for v in range(-5,16,5):
        for top,bottom in [(55,99),(128,182)]:
            rule(a,x(v),top,x(v),bottom,ZERO if v==0 else GRID,1.25 if v==0 else .75)
        text(a,x(v),191,str(v).replace("-","−"),9.3,"center",MUTED)
    for y,name,(l,u),color in zip((78,151),("CD28⁺CD57⁺","CD28⁻CD57⁺"),
                                  differences(),(MUTED,TEAL)):
        text(a,254,y-37,name,10.2,color=color,bold=True)
        label=("Order unresolved" if l<=0<=u else ("X > Y" if l>0 else "Y > X"))
        text(a,500,y-37,label,9.65,"right",color,True)
        rule(a,x(l),y,x(u),y,color,3.4,4)
        for v in (l,u):
            rule(a,x(v),y-6.2,x(v),y+6.2,color,1.65,4)
        # Keep the limits outside the interval and away from the grid lines.
        pos,align = (x(u)+10,"left") if u<10 else (x(l)-10,"right")
        text(a,pos,y,f"[{l}, {u}]".replace("-","−"),10.1,align,color,True).set_bbox(
            dict(facecolor="white",edgecolor="none",pad=1.3))
    text(a,378,213,"X − Y (percentage points)",9.6,"center",MUTED)
    export(f,out/"fig1","Donor differences from two archived quadrant tables",
           "Worked example using two artificial records on one instrument.", extra)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("."))
    parser.add_argument("--extra",action="store_true",help="Also render SVG, 600 dpi PNG and 1200 dpi TIFF")
    args=parser.parse_args()
    plot(args.out,args.extra)
