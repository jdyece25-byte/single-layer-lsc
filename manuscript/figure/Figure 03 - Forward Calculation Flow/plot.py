"""Figure 3 for Small. Run from this folder with Python 3 and Matplotlib."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Arc, Circle, Polygon, Rectangle, FancyArrowPatch

import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from output import arguments
HERE = arguments(__file__).out
STEM = HERE / "Figure3"
ink, blue, red = "#172837", "#135988", "#AF2E32"
# Leave a wider left gutter for the vertical headings at fixed canvas width.
X0, X1, TOP, H = -3.06, 19.25, -1.77, 25.57
HEADING_X = (X0 + .04 - 1.245) / 2
W = X1-X0
BODY, SPAN = 1.89, 13.77
MID = BODY + SPAN/2
REGION_PT = 27.6
INPUT_SHADE, FUNCTION_SHADE, RESULT_SHADE = "#FDEFEF", "#F3EEFC", "#EBF5FF"
plt.rcParams.update({"font.family":"Arial", "mathtext.fontset":"stix", "pdf.fonttype":42,
                     "svg.fonttype":"path", "axes.unicode_minus":False, "text.color":"black"})


def forward(ax):
    """Draw the inputs, forward calculation and output in three horizontal bands."""
    ax.set(xlim=(X0,X1),ylim=(H,TOP))
    ax.set_axis_off()

    def text(x,y,s,pt=12,weight="normal",ha="center",**kw):
        return ax.text(x,y,s,fontsize=pt,va="center",ha=ha,color="black",weight=weight,zorder=9,**kw)

    def regions():
        for top,bottom,fill,heading in [
                (TOP,1.62,INPUT_SHADE,"Input"),
                (1.74,22.38,FUNCTION_SHADE,"Function"),
                (22.50,H,RESULT_SHADE,"Result")]:
            ax.add_patch(Rectangle((X0+.04,top+.04),W-.08,bottom-top-.08,
                                   fc=fill,ec="black",lw=1.65,zorder=0))
            text(HEADING_X,(top+bottom)/2,heading,REGION_PT,"bold",rotation=90)

    def crossing(x,y=1.68):
        # Leave a narrow gap where a connector passes through two section borders.
        ax.add_patch(Rectangle((x-.08,y-.15),.16,.30,fc="white",ec="none",zorder=.5))

    def box(x,y,w,h):
        ax.add_patch(Rectangle((x,y), w, h, facecolor="white", edgecolor=ink, lw=.94, zorder=1))

    def line(*pts,c=ink,lw=1,z=4):
        ax.plot(*zip(*pts),color=c,lw=lw,solid_capstyle="round",solid_joinstyle="round",zorder=z)

    def arrow(*pts,c=ink,lw=1,size=10):
        if len(pts)>2:line(*pts[:-1],c=c,lw=lw)
        ax.add_patch(FancyArrowPatch(pts[-2],pts[-1],arrowstyle="-|>",mutation_scale=size,
                                    shrinkA=0,shrinkB=.25,color=c,lw=lw,zorder=5))

    def dot(x,y,r=.04,c=ink):
        ax.add_patch(Circle((x,y),r,fc=c,ec=c,lw=.5,zorder=6))

    def inp(x,y,s,r=.365,fs=12.4,c=red):
        ax.add_patch(Circle((x,y),r,ec=c,fc="white",lw=1.05,zorder=6))
        text(x,y,s,fs)

    def stage(y, height, num, title, output, pt=22):
        box(BODY,y,SPAN,height)
        cy=y+height/2
        text(BODY+.55,cy,num,22,"bold")
        text(BODY+1.16,cy,title,pt,"bold",ha="left")
        text(13.42,cy,output,29)

    def inputs():
        # Keep each progression together, with its own lead into step 1.
        def group(x,w,name):
            ax.add_patch(Rectangle((x,-1.46),w,2.84,fc="none",ec="#9A6064",
                                   lw=.85,ls=(0,(3,2.4))))
            text(x+w/2,-1.06,name,15.4,"bold")

        for j in range(1,5):
            x=4.04+(j-1)*2.40
            group(x,2.27,f"Series {j}" if j<=3 else "Mixing")
            if j<4:
                labels=[fr"$E_{{00,{j}}}$",fr"$\Delta_{j}$",fr"$S_{j}$",fr"$\sigma_{j}$"]
                for i,label in enumerate(labels):
                    inp(x+.60+1.07*(i%2),-.20+1.02*(i//2),label,.46,13.6 if i==0 else 18,red)
            else:
                inp(x+1.135,-.20,r"$q_1$",.46,18,red)
                inp(x+1.135,.82,r"$q_2$",.46,18,red)
            cx=x+1.135
            crossing(cx)
            end=(cx,6.36,11.19,cx)[j-1]
            if end==cx:
                arrow((cx,1.38),(cx,3.04),c=red)
            else:
                arrow((cx,1.38),(cx,2.02),(end,2.02),(end,3.04),c=red)

        group(-1.245,5.10,"LSC Parameters")
        group(13.695,5.10,"PV Parameters")
        # Nest the input lines by their destination to limit crossings.
        for x,label,r,lane,bend in [
                (-.64,r"$Q$",.45,-.64,1.60),(.46,r"$G$",.45,.08,1.95),
                (1.56,r"$t$",.45,.88,2.13),(2.97,"SWA\nOr AVT",.66,1.51,2.42)]:
            inp(x,.31,label,r,11.2 if r>.6 else 18)
            crossing(x)
            if x!=lane:
                line((x,.31+r),(x,bend),(lane,bend),c=red)
        arrow((1.51,2.42),(1.51,6.15),(BODY,6.15),c=red)
        arrow((.88,2.13),(.88,8.82),(BODY,8.82),c=red)
        dot(.88,7.05,.045,c=red)
        arrow((.88,7.05),(BODY,7.05),c=red)

        # G branches to photon transport and photocurrent. The arc crosses Q without joining.
        gx,qy,r=.08,15.215,.17
        line((gx,1.95),(gx,qy-r),c=red)
        dot(gx,11.38,.045,c=red)
        arrow((gx,11.38),(BODY,11.38),c=red)
        arrow((-.64,.76),(-.64,qy),(BODY,qy),c=red)
        for color,weight,z in [(FUNCTION_SHADE,4.5,7),(red,1,8)]:
            ax.add_patch(Arc((gx,qy),2*r,2*r,theta1=-90,theta2=90,ec=color,lw=weight,zorder=z))
        arrow((gx,qy+r),(gx,17.955),(BODY,17.955),c=red)

        for i,(label,end) in enumerate([(r"$E_g$",17.955),(r"$J_0$",19.92),
                                        (r"$n$",20.53),(r"$r_s$",21.15),(r"$r_{\rm sh}$",21.77)]):
            x=14.265+.99*i
            lane=16.035+.5475*i
            bend=2.90-.29*i
            inp(x,.31,label,.45,17.5,red)
            crossing(x)
            if i==4:
                arrow((x,.76),(x,end),(BODY+SPAN,end),c=red)
            else:
                arrow((x,.76),(x,bend),(lane,bend),(lane,end),(BODY+SPAN,end),c=red)

    def spectrum():
        stage(3.04,1.87,"1","FC Absorption Spectrum",r"$F(E)$")
        arrow((MID,4.91),(MID,5.46))
        stage(5.46,1.87,"2","Match SWA Or AVT",r"$A$")
        arrow((MID,7.33),(MID,7.88))
        stage(7.88,1.87,"3","Absorption & Optical Depth",r"$\alpha(E),\ \tau(E)$",21)

    def transport():
        # The three branches feed the edge photon flux in parallel.
        panels=[
            (BODY,5.04,"4a","Photon Transport",r"$s(z),\ P_{\rm edge}$",r"$P_{\rm esc},\ P_{\rm reabs}$"),
            (7.11,4.38,"4b","Solar Absorption",r"$a(E),\ N_{\rm abs}$",None),
            (11.69,3.97,"4c","KS Emission",r"$p(E)$",None)]
        for x,w,num,title,first,second in panels:
            cx=x+w/2
            arrow((cx,9.75),(cx,10.38))
            box(x,10.38,w,3.08)
            text(cx,10.81,num,18,"bold")
            text(cx,11.41,title,17,"bold")
            if second:
                text(cx,12.16,first,22)
                text(cx,12.97,second,22)
            else:
                text(cx,12.55,first,27)
            arrow((cx,13.46),(cx,14.00))
        stage(14.00,2.43,"5","Edge Photon Flux",r"$\Phi_{\rm edge}(E)$")
        arrow((MID,16.43),(MID,16.96))

    def circuit():
        y,b=20.305,21.615
        line((7.92,20.675),(7.92,y),(10.6,y))
        line((7.92,21.245),(7.92,b),(11.808,b))
        ax.add_patch(Circle((7.92,20.96),.30,fc="white",ec=ink,lw=1,zorder=4))
        arrow((7.92,21.185),(7.92,20.74),size=11.168)
        text(7.30,20.955,r"$J_{\rm ph}$",15.2)
        line((9.008,y),(9.008,b))
        ax.add_patch(Polygon([(8.816,20.745),(9.2,20.745),(9.008,21.17)],fc="white",ec=ink,lw=1,zorder=5))
        line((8.816,21.17),(9.2,21.17))
        line((9.992,y),(9.992,20.595),*[(9.992+.092*(-1)**j,20.645+.105*j) for j in range(7)],
             (9.992,21.325),(9.992,b))
        text(10.46,20.965,r"$r_{\rm sh}$",14.7)
        line((10.6,y),*[(10.64+.0848*j,y+.092*(-1)**j) for j in range(7)],(11.192,y),(11.808,y))
        text(10.904,20.015,r"$r_s$",14.7)
        for xx in (9.008,9.992):
            for yy in (y,b):dot(xx,yy)
        text(12.032,y,"+",14.5)
        text(12.032,b,"−",14.5)
        text(12.032,20.965,r"$V$",15.5)

    def pv():
        stage(16.96,1.99,"6","PV Photocurrent Density",r"$J_{\rm ph}$")
        arrow((MID,18.95),(MID,19.48))
        stage(19.48,2.73,"7","Single Diode",r"$J(V)$")
        circuit()
        center, radius = (MID,(22.50+H)/2), 1.12
        ax.add_patch(Circle(center,radius,fc="white",ec=blue,lw=2.25,zorder=5))
        text(*center,"PCE",22,"bold")
        crossing(MID,22.44)
        arrow((center[0],22.21),(center[0],center[1]-radius),lw=1.5,size=12)

    regions()
    inputs()
    spectrum()
    transport()
    pv()

CAPTION = (
    "Figure 3. Forward calculation of power conversion efficiency (PCE). Shading distinguishes inputs "
    "(red), functions (purple) and the result (blue). Each series represents one Franck–Condon progression. KS denotes "
    "the Kennard–Stepanov relation. In step 4a, s is the photon survival probability for a "
    "square waveguide (Equation 4). "
    "The model combines the first emission with four generations of re-emission. "
    "Photocurrent density is defined per unit PV area and PCE per unit illuminated aperture."
)

def save():
    fig = plt.figure(figsize=(W/2,(H-TOP)/2), facecolor="white")
    forward(fig.add_axes((0,0,1,1)))
    for ext in ("svg","pdf","png"):
        fig.savefig(STEM.with_suffix("."+ext),dpi=600,facecolor="white")
    (HERE / (STEM.name+"-caption.txt")).write_text(CAPTION+"\n",encoding="utf-8-sig")
    plt.close(fig)

if __name__=="__main__":
    save()
