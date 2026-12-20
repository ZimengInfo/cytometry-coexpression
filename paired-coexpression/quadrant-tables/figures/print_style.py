"""Common print style for the three manuscript figures, in typographic points."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle

W = 504  # seven inches, the full text width to within 0.2 percent
INK, MUTED = "#142C3C", "#324D60"
TEAL, RUST = "#00686D", "#9E401D"
GRID, ZERO = "#C0CED4", "#6B8391"
WASH, PALE = "#E7EFF3", "#F0F4F6"

mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "text.color": INK,
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt":"cytometry-4.1",
    "pdf.use14corefonts": False, "text.usetex": False, "path.simplify": False,
    "savefig.bbox": None, "savefig.facecolor": "white", "savefig.transparent": False,
    "axes.unicode_minus": True, "figure.autolayout":False
})


def page(height):
    f = plt.figure(figsize=(W/72, height/72), dpi=144, facecolor="white")
    a = f.add_axes((0,0,1,1), xlim=(0,W), ylim=(height,0))
    a.set_axis_off()
    return f, a


def text(a, x, y, s, size=9.5, align="left", color=INK, bold=False):
    return a.text(x,y,str(s),fontsize=size,ha=align,va="center",color=color,
                  fontweight="bold" if bold else "normal",zorder=7)


def rule(a, x, y, endx, endy, color=GRID, width=0.75, z=2):
    a.plot([x,endx],[y,endy],color=color,lw=width,solid_capstyle="butt",zorder=z)


def block(a, x, y, width, height, color, z=1):
    a.add_patch(Rectangle((x,y),width,height,facecolor=color,edgecolor="none",zorder=z))


def point(a, x, y, shape, fill, size, edge=None, width=0):
    a.plot([x],[y],marker=shape,markersize=size,markeredgecolor=edge or fill,
           markerfacecolor=fill,markeredgewidth=width,linestyle="none",zorder=6)


def signed(x):
    return f"{float(x):+.1f}".replace("-", "−")


def export(f, path, title, subject, extra=False):
    """PDF and SVG are native vector output. Each raster is independently rendered."""
    path = Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    f.savefig(path.with_suffix(".pdf"), metadata={"Title":title, "Subject":subject,
               "Creator":"Python / Matplotlib", "CreationDate":None})
    if extra:
        f.savefig(path.with_suffix(".svg"),metadata={"Title":title,"Description":subject,"Date":None})
        f.savefig(path.with_suffix(".png"),dpi=600,metadata={"Title":title,"Description":subject})
        # Lossless RGB TIFF. The canvas is drawn directly at the target resolution.
        from PIL import Image
        f.set_dpi(1200)
        f.canvas.draw()
        im = Image.frombuffer("RGBA",f.canvas.get_width_height(),f.canvas.buffer_rgba(),
                              "raw","RGBA",0,1).convert("RGB")
        im.save(path.with_suffix(".tif"),dpi=(1200,1200),compression="tiff_lzw")
        im.close()
    plt.close(f)
