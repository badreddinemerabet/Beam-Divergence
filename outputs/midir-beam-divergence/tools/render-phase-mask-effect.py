"""Make the figure from the checked phase-mask simulations."""
from pathlib import Path
import math

import numpy as np
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
OUT = HERE.parent
DATA = np.load(HERE / "phase-mask-effect-data.npz")
Z, WIDTH, POWER = (DATA[name] for name in ("z", "width", "power"))
GAIN = WIDTH[:,0] - WIDTH[:,1]
FLOOR = 1.36

INK = "#1b2c37"
MUTED = "#495f6d"
AXIS = "#5d707c"
GRID = "#e3eaed"
REF = "#176e9b"
MASK = "#c15321"
TRIAL = "#a2afb9"
LIMIT = "#6f748b"

image = Image.new("RGB", (1780,1260), "#ffffff")
draw = ImageDraw.Draw(image)


def font(size, bold=False):
    return ImageFont.truetype("C:/Windows/Fonts/" + ("segoeuib.ttf" if bold else "segoeui.ttf"), size)


title_font, sub_font = font(45,True), font(24)
heading_font, label_font = font(27,True), font(22)
small_font, tick_font, annotation_font = font(20), font(18), font(21,True)


def disk(x, y, radius, color, rim=None, line_width=2):
    draw.ellipse((x-radius,y-radius,x+radius,y+radius), fill=color, outline=rim, width=line_width)


def dashed(start, end, fill, width=2, dash=9, gap=6):
    length = math.dist(start,end)
    if length == 0:
        return
    unit = ((end[0]-start[0])/length, (end[1]-start[1])/length)
    for pos in range(0, math.ceil(length), dash+gap):
        stop = min(pos+dash,length)
        draw.line((start[0]+unit[0]*pos,start[1]+unit[1]*pos,
                   start[0]+unit[0]*stop,start[1]+unit[1]*stop), fill=fill, width=width)


def text_with_bg(x,y,text,fill=INK,anchor="lm",f=small_font):
    box = draw.textbbox((x,y),text,font=f,anchor=anchor)
    draw.rounded_rectangle((box[0]-5,box[1]-2,box[2]+5,box[3]+2), radius=3, fill="#ffffff")
    draw.text((x,y),text,font=f,anchor=anchor,fill=fill)


class Axes:
    def __init__(self, box, xlim, ylim):
        self.left,self.top,self.right,self.bottom = box
        self.xmin,self.xmax = xlim
        self.ymin,self.ymax = ylim

    def x(self,x):
        return self.left+(x-self.xmin)*(self.right-self.left)/(self.xmax-self.xmin)

    def y(self,y):
        return self.bottom-(y-self.ymin)*(self.bottom-self.top)/(self.ymax-self.ymin)

    def point(self,x,y):
        return self.x(x),self.y(y)

    def build(self, xticks, yticks, xfmt, yfmt, xlabel, ylabel):
        for tick in xticks:
            x = self.x(tick)
            draw.line((x,self.top,x,self.bottom), fill=GRID, width=2)
            draw.line((x,self.bottom,x,self.bottom+6), fill=AXIS, width=2)
            draw.text((x,self.bottom+12), xfmt(tick), fill=MUTED, font=tick_font, anchor="mt")
        for tick in yticks:
            y = self.y(tick)
            draw.line((self.left,y,self.right,y), fill=GRID, width=2)
            draw.line((self.left-6,y,self.left,y), fill=AXIS, width=2)
            draw.text((self.left-13,y), yfmt(tick).replace("-", "−"), fill=MUTED, font=tick_font, anchor="rm")
        draw.line((self.left,self.top,self.left,self.bottom,self.right,self.bottom), fill=AXIS, width=2)
        draw.text(((self.left+self.right)/2,self.bottom+52), xlabel, font=label_font, fill=INK, anchor="mt")
        label = Image.new("RGBA",(420,37))
        ImageDraw.Draw(label).text((210,18),ylabel,anchor="mm",font=label_font,fill=INK)
        label = label.rotate(90,expand=True)
        image.paste(label,(self.left-105,(self.top+self.bottom-label.height)//2),label)

    def series(self, x_values, y_values, fill, width=4):
        draw.line([self.point(float(x),float(y)) for x,y in zip(x_values,y_values)],
                  fill=fill,width=width,joint="curve")

    def header(self, index, title, description):
        draw.text((self.left,self.top-84), f"({index})  {title}", font=heading_font, fill=INK)
        draw.text((self.left,self.top-42), description, font=small_font, fill=MUTED)


draw.text((82,41), "The phase mask narrows the 10 km spot by 0.46 mm", font=title_font, fill=INK)
draw.text((84,105), "Fresnel simulation  •  4 µm top-hat beam  •  15 cm transmitter  •  2 cm receiver radius",
          font=sub_font, fill=MUTED)
for x,color,label in [(87,REF,"Tuned focus only"),(382,MASK,"Selected quartic mask")]:
    draw.line((x,166,x+45,166),fill=color,width=5)
    disk(x+22,166,5,color)
    draw.text((x+57,166),label,anchor="lm",font=small_font,fill=INK)
draw.line((84,197,1697,197),fill=GRID,width=2)

# A: optimization plane. Gray points include only centered initial-sweep cases
# in the displayed power window, evaluated every 250 m.
a = Axes((181,308,830,553),(1.344,1.382),(-1.0,1.0))
a.header("a","How the mask was selected","Each gray dot is a centered setting from the initial sweep.")
draw.rectangle((a.left,a.top,a.x(FLOOR),a.bottom),fill="#f3f4f7")
a.build([1.35,1.36,1.37,1.38],[-1,-.5,0,.5,1],
        lambda v:f"{v:.2f}",lambda v:f"{v:g}",
        "Lowest receiver power over 1–10 km (%)","Reduction in largest FWHM (mm)")
dashed((a.left,a.y(0)),(a.right,a.y(0)),AXIS,dash=7,gap=6)
dashed((a.x(FLOOR),a.top),(a.x(FLOOR),a.bottom),LIMIT,width=2,dash=8,gap=5)
for power,gain in DATA["scatter"]:
    disk(*a.point(power,gain),3.1,TRIAL)
disk(*a.point(POWER[-1,0],0),8,REF,"white",2)
disk(*a.point(POWER[-1,1],GAIN[-1]),8,MASK,"white",2)
disk(*a.point(POWER[-1,1],GAIN[-1]),11,None,MASK,2)
text_with_bg(a.x(1.346),a.y(-.82),"Below 1.36% floor",fill=LIMIT)
target = a.point(POWER[-1,1],GAIN[-1])
marker_label = (a.x(1.367),a.y(.72))
draw.line((target[0]+10,target[1]-4,marker_label[0]-8,marker_label[1]+4),fill=MASK,width=2)
text_with_bg(*marker_label,"Selected mask",fill=MASK,f=annotation_font)

# B: differences keep the actual millimetre-scale changes visible.
b = Axes((1022,308,1671,553),(1,10),(0,3.0))
b.header("b","Spot narrowing along the link","Positive values mean a smaller FWHM with the mask.")
b.build([1,2,4,6,8,10],[0,1,2,3],lambda v:f"{v:g}",lambda v:f"{v:g}",
        "Propagation distance (km)","Focus-only FWHM − mask FWHM (mm)")
b.series(Z,GAIN,MASK,5)
disk(*b.point(1,GAIN[0]),7,MASK,"white")
disk(*b.point(10,GAIN[-1]),7,MASK,"white")
text_with_bg(b.x(1.23),b.y(2.83),f"{GAIN[0]:.2f} mm",fill=MASK,f=annotation_font)
text_with_bg(b.x(9.82),b.y(.69),f"{GAIN[-1]:.3f} mm",fill=MASK,anchor="rm",f=annotation_font)

# C: show the actual threshold crossing with a tightly labelled radial zoom.
c = Axes((181,823,830,1074),(136.5,137.7),(49.55,50.45))
c.header("c","Half-maximum edge at 10 km","Zoomed view. Each curve is scaled to its own on-axis peak.")
c.build([136.6,136.8,137,137.2,137.4,137.6],[49.6,49.8,50,50.2,50.4],
        lambda v:f"{v:.1f}",lambda v:f"{v:.1f}",
        "Radius from beam axis (mm)","Irradiance (% of on-axis peak)")
dashed((c.left,c.y(50)),(c.right,c.y(50)),LIMIT,width=2)
for i,color in enumerate((REF,MASK)):
    radius = WIDTH[-1,i]/2
    c.series(DATA["r_mm"],DATA["curves"][:,i],color)
    dashed(c.point(radius,50),c.point(radius,49.55),color,width=2,dash=5,gap=5)
    disk(*c.point(radius,50),7,color,"white")
a0,a1 = c.x(WIDTH[-1,1]/2),c.x(WIDTH[-1,0]/2)
y = c.y(50.24)
draw.line((a0,y,a1,y),fill=INK,width=2)
draw.polygon([(a0,y),(a0+8,y-4),(a0+8,y+4)],fill=INK)
draw.polygon([(a1,y),(a1-8,y-4),(a1-8,y+4)],fill=INK)
text_with_bg((a0+a1)/2,c.y(50.33),f"{GAIN[-1]/2:.3f} mm shift in radius",anchor="mm")

# D: at the far endpoint the mask barely clears the same power floor.
d = Axes((1022,823,1671,1074),(9.5,10),(1.335,1.55))
d.header("d","Power margin at the far end",
         f"At 10 km: {POWER[-1,0]:.5f}% with focus only, {POWER[-1,1]:.5f}% with the mask.")
d.build([9.5,9.6,9.7,9.8,9.9,10],[1.35,1.4,1.45,1.5,1.55],
        lambda v:f"{v:.1f}",lambda v:f"{v:.2f}",
        "Propagation distance (km)","Power in 2 cm receiver radius (%)")
dashed((d.left,d.y(FLOOR)),(d.right,d.y(FLOOR)),LIMIT,width=2,dash=9,gap=5)
for i,color in enumerate((REF,MASK)):
    d.series(Z[Z>=9.5],POWER[Z>=9.5,i],color)
    disk(*d.point(10,POWER[-1,i]),7,color,"white")
text_with_bg(d.x(9.52),d.y(FLOOR)-14,"1.36% minimum",fill=LIMIT)

draw.line((84,1166,1697,1166),fill=GRID,width=2)
draw.text((84,1185),"At 1 km, core power drops from 17.38% to 12.63%, and the strongest outer ring rises from 39.7% to 54.0% of peak.",
          font=small_font,fill=MUTED)
path = OUT / "phase-mask-optimization-effect.png"
image.save(path,dpi=(300,300))
print(path)
