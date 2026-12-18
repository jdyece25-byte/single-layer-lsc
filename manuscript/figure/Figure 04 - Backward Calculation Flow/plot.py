"""Figure 4. Multistart optimization used for the SWA and AVT sweeps."""
from pathlib import Path
from math import cos, sin, radians

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Polygon, Rectangle

import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from output import arguments
OUT = arguments(__file__).out
STEM = "Figure4"
CAPTION = (
    "Figure 4. Multistart optimization of PCE with 219 initial designs. Red, purple and blue outlines mark "
    "the inputs, functions and result, respectively. The standard sweep of geometric gain (G) and "
    "quantum yield (Q) is extended to include external radiative efficiency (ERE), series "
    "resistance and shunt resistance. The five inputs are fixed during each optimization. "
    "SWA and AVT are swept separately from 10% to 90% in steps of five percentage points. "
    "For each trial spectrum and PV bandgap, the forward model adjusts the absorption amplitude "
    "to match the target. BFGS uses Armijo backtracking. The best PCE for each device is the "
    "highest valid value across all starts and 34 targets."
)
INK = "#172837"
X0, X1, TOP, H = -1.03, 18.73, -1.07, 21.41
W = X1-X0
REGION_PT = 24.4
INPUT_SHADE, FUNCTION_SHADE, RESULT_SHADE = "#FBE0DF", "#E7DDF8", "#D8EBFF"


def draw():
    plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "mathtext.fontset": "stix",
                         "pdf.fonttype": 42, "svg.fonttype": "path", "text.color": "black"})
    fig = plt.figure(figsize=(W/2, (H-TOP)/2), facecolor="white")
    ax = fig.add_axes([0,0,1,1], xlim=(X0,X1), ylim=(H,TOP))
    ax.set_axis_off()

    def text(x, y, s, size=11.7, bold=False, **kw):
        ax.text(x, y, s, fontsize=size, fontweight="bold" if bold else "normal",
                ha="center", va="center", linespacing=1.18, color="black", zorder=6, **kw)

    for top,bottom,outline,label in [
            (TOP,1.99,"#BD454B","Input"),
            (2.11,18.54,"#8254AE","Function"),
            (18.66,H,"#3378BA","Result")]:
        ax.add_patch(Rectangle((X0+.04,top+.04),W-.08,bottom-top-.08,
                               fc="white",ec=outline,lw=1.7,zorder=-2))
        ax.text(X0+.765,(top+bottom)/2,label,fontsize=REGION_PT,weight="bold",
                color="black",rotation=90,rotation_mode="anchor",ha="center",va="baseline",zorder=6)

    def arrow(*points, color=INK):
        if len(points)>2:
            ax.plot(*zip(*points[:-1]), color=INK, lw=1.15, solid_joinstyle="round",
                    solid_capstyle="round", zorder=3)
        ax.add_patch(FancyArrowPatch(points[-2],points[-1],arrowstyle="-|>",mutation_scale=12,
                                     shrinkA=0,shrinkB=.4,lw=1.15,color=color,zorder=4))

    def box(x,y,w,h,title,body):
        ax.add_patch(Rectangle((x-w/2,y-h/2),w,h,ec=INK,fc="white",
                               lw=1.12,zorder=2))
        # Center the title and body together, independently of the watermark.
        lines = body.count("\n")+1
        gap = .49 if lines == 1 else .47
        text(x,y-(gap+.40*(lines-1))/2,title,12.8,True)
        text(x,y+gap/2,body,11.9)

    def figure3(x,y,w,h):
        # The three horizontal bands follow the input, function and result in Figure 3.
        x0, y0 = x-w/2, y-h/2
        for pos,shade,frac in [(0,INPUT_SHADE,.30),(.30,FUNCTION_SHADE,.40),(.70,RESULT_SHADE,.30)]:
            ax.add_patch(Rectangle((x0,y0+pos*h),w,frac*h,fc=shade,ec="none",zorder=1))
        for pos in (.30,.70):
            ax.plot([x0,x0+w],[y0+pos*h]*2,color="white",lw=1.4,solid_capstyle="butt",zorder=1.5)
        ax.add_patch(Rectangle((x0,y0),w,h,ec=INK,fc="none",lw=1.12,zorder=2))
        for fraction, label in [(.15,"Input"),(.50,"Function"),(.85,"Result")]:
            ax.text(x,y0+h*fraction,label,fontsize=14.0,weight="bold",ha="center",
                    va="center",color="black",alpha=.30,zorder=2)
        ax.text(x,y,"PCE Calculation\n(Figure 3)",fontsize=21,weight="bold",ha="center",
                va="center",linespacing=1.50,color="black",zorder=6)

    def decision(x,y,w,h,title):
        ax.add_patch(Polygon([(x-w/2,y),(x,y-h/2),(x+w/2,y),(x,y+h/2)],
                             fc="white",ec=INK,lw=1.12,zorder=2))
        text(x,y,title,11.9,True)

    def branch(x,y,label):
        text(x,y,label,10.9,True,bbox=dict(fc="white",ec="none",pad=1.4))

    def watermarks():
        # Under the text and connectors, above the white node backgrounds.
        inner, outer = "#8461CD", "#F8B827"

        def stroke(points, color, width):
            ax.plot(*zip(*points),color=color,lw=width*36,alpha=.29,
                    solid_joinstyle="round",solid_capstyle="butt",zorder=2.2)

        def head(x,y,angle,color,length=.86,half=.62):
            a=radians(angle)
            dx,dy=cos(a),sin(a)
            base=x-length*dx,y-length*dy
            ax.add_patch(Polygon([(x,y),(base[0]-half*dy,base[1]+half*dx),
                                  (base[0]+half*dy,base[1]-half*dx)],
                                 fc=color,ec="none",alpha=.34,zorder=2.3))

        def arc(x,y,rx,ry,start,end):
            angles=[radians(start+(end-start)*j/48) for j in range(49)]
            return [(x+rx*cos(a),y+ry*sin(a)) for a in angles]

        # PCE, gradient, BFGS, design update and back to PCE.
        rx,ry=3.37,3.035
        tips=[-98,-163,-278,-343,-458]
        for start,tip in zip(tips,tips[1:]):
            def curve(delta,a,b):
                return arc(mid,8.985,rx+delta,ry+delta,a,b)
            base=tip+16
            path=curve(.29,start-5,base)
            path += [curve(.62,base,base)[0],curve(0,tip,tip)[0],curve(-.62,base,base)[0]]
            path += curve(-.29,base,start-5)
            ax.add_patch(Polygon(path,fc=inner,ec="none",alpha=.32,zorder=2.2))

        # A new start or target returns to initialization along the right.
        turn=[(mid,17.16)]+arc(17.22,16.28,.88,.88,90,0)
        turn+=arc(17.32,init_y+.78,.78,.78,0,-90)
        turn+=arc(4.35,4.85,.93,4.85-init_y,-90,-180)
        stroke(turn,outer,.38)
        for x,y,angle in [(14.92,17.16,0),(18.10,11.82,-90),
                          (18.10,6.34,-90),(14.12,init_y,180)]:
            head(x,y,angle,outer,.76,.44)
        head(left+.12,4.09,119,outer,.68,.43)

        # Both stopping branches lead to comparison. Only No leads to PCE.
        for x,direction in [(left,1),(right,-1)]:
            rail=[(x,12.62)]+arc(x+direction,13.99,direction,1,180,90)+[(mid,14.99)]
            stroke(rail,outer,.36)
            head(x,14.54,90,outer,.55,.42)
        stroke([(mid,14.99),(mid,18.91)],outer,.38)
        head(mid,18.91,90,outer,.48,.34)

    mid, left, right = 8.85, 3.42, 14.28
    init_top, init_bottom, init_w = 2.37, 4.21, 17.12
    init_y = (init_top+init_bottom)/2
    bus_y = 1.79
    red = "#AF2E32"
    def input_group(x, width, title, shade, outline, labels):
        ax.add_patch(Rectangle((x,-.73),width,2.38,fc=shade,ec=outline,lw=.88,zorder=0))
        text(x+width/2,-.30,title,14.0,True)
        for i, label in enumerate(labels):
            cx = x + width*(i+.5)/len(labels)
            ax.add_patch(Circle((cx,.86),.68,fc="white",ec=red,lw=1.15,zorder=2))
            text(cx,.86,label,13.3 if label=="ERE" else 16.5)
            ax.plot([cx,cx],[1.54,bus_y],color=red,lw=1.15,zorder=3)
        return x+width*.5/len(labels), x+width*(1-.5/len(labels))

    first, _ = input_group(.29,6.72,"Standard Approach","#FFDC85","#AE7606",(r"$G$",r"$Q$"))
    _, last = input_group(7.33,10.08,"Photovoltaic Nonidealities","#9CE1C6","#197557",
                ("ERE",r"$R_s$",r"$R_{\rm sh}$"))
    # Enter the top and right sides at their midpoints.
    ax.plot([first,last],[bus_y,bus_y],color=red,lw=1.15,zorder=3)
    ax.add_patch(Rectangle((mid-.09,1.89),.18,.32,fc="white",ec="none",zorder=-1))
    arrow((mid,bus_y),(mid,init_top),color=red)
    box(mid,init_y,init_w,init_bottom-init_top,"Initialize one run",
        r"Fix SWA or AVT (10–90%) and set $H_0=I$." "\n"
        "Select an initial design (91 fitted spectra + 128 Sobol samples).")
    model_y, model_h = 5.95, 2.58
    arrow((left,init_bottom),(left,model_y-model_h/2))

    # Forward model, derivative and update are one closed iteration.
    figure3(left,model_y,6.28,model_h)
    arrow((left,model_y+model_h/2),(left,7.88))
    box(left,8.91,6.28,2.06,"PCE gradient",
        "Differentiate PCE subject to\nthe SWA or AVT constraint.")
    arrow((left,9.94),(left,10.80))
    decision(left,12.02,4.55,2.44,"Converged,\nat iteration limit\nor PCE ≈ 0?")
    arrow((5.695,12.02),(6.73,12.02))
    branch(6.20,12.02,"No")
    box(mid,12.02,4.24,2.44,"BFGS step",
        "Test a step with\nArmijo backtracking.")
    arrow((10.97,12.02),(12.005,12.02))
    decision(right,12.02,4.55,2.44,"Sufficient\nPCE gain?")
    arrow((right,10.80),(right,9.94))
    branch(right,10.38,"Yes")
    box(right,8.91,6.28,2.06,"Update the design",
        "Keep the new spectrum\nand PV bandgap.")
    arrow((right,7.88),(right,7.04))
    box(right,5.95,6.28,2.18,"Update the inverse Hessian",
        "Use the accepted step and the\nchange in the PCE gradient.")
    arrow((11.14,5.95),(6.56,5.95))
    watermarks()

    # Both stopping paths join the per-target comparison.
    for x,label in [(left,"Yes"),(right,"No")]:
        arrow((x,13.24),(x,14.17))
        branch(x,13.71,label)
    box(mid,15.03,17.12,1.72,"Compare completed runs",
        "Retain the highest valid PCE and its design for the current target.")
    arrow((mid,15.89),(mid,16.17))
    decision(mid,17.16,6.12,1.98,"More starts\nor targets?")
    arrow((11.91,17.16),(18.10,17.16),(18.10,init_y),(mid+init_w/2,init_y))
    branch(12.61,17.16,"Yes")
    result_y, radius = (18.66+H)/2, 1.14
    ax.add_patch(Rectangle((mid-.09,18.44),.18,.32,fc="white",ec="none",zorder=-1))
    arrow((mid,18.15),(mid,result_y-radius))
    branch(mid+.56,18.27,"No")
    ax.add_patch(Circle((mid,result_y),radius,fc="white",ec="#245682",lw=1.8,zorder=2))
    text(mid,result_y,"Best PCE",14.5,True)
    return fig


def save(folder=OUT):
    fig=draw()
    for ext in ("pdf","svg","png"):
        fig.savefig(folder/f"{STEM}.{ext}", dpi=600, facecolor="white")
    (folder/f"{STEM}-caption.txt").write_text(CAPTION+"\n",encoding="utf-8-sig")
    plt.close(fig)


if __name__=="__main__":
    save()
