"""Render the analytic upper bound in the README with the standard library."""
from math import sqrt
from pathlib import Path


def render():
    # Use the accuracy to parameterize the steep part of the curve near C_XX = 1.
    def x(c):
        return 96 + 810*(c-0.98)/0.02

    def y(p):
        return 365 - 25*(p-0.50)*100

    def limit(p):
        return sqrt(1-(2*p-1)**2)

    def coord(p):
        return f"{x(limit(p)):.3f},{y(p):.3f}"

    def label(a,b,value,size=17,color="#345365",anchor="start",weight=400):
        return (f'<text x="{a:.2f}" y="{b:.2f}" font-size="{size}" fill="{color}" '
                f'text-anchor="{anchor}" font-weight="{weight}">{value}</text>')

    def segment(a,b,c,d,color="#dce7e9",weight=1,dash="none"):
        return (f'<line x1="{a:.2f}" y1="{b:.2f}" x2="{c:.2f}" y2="{d:.2f}" '
                f'stroke="{color}" stroke-width="{weight}" stroke-dasharray="{dash}"/>')

    teal, rust, ink = "#056867", "#a4391c", "#162f41"
    pmax = (1+sqrt(1-0.98**2))/2
    curve = "M" + " L".join(coord(pmax-(pmax-0.50)*i/360) for i in range(361))
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="456" viewBox="0 0 960 456" role="img">',
        '<title>Upper limit on prediction accuracy for a given X correlation</title>',
        '<desc>The 55 percent model reaches the bound at 99.499 percent correlation. At 99.9 percent correlation, the ceiling drops to 52.24 percent.</desc>',
        '<rect width="960" height="456" fill="#ffffff"/>',
        '<g font-family="DejaVu Sans, Arial, sans-serif">',
        label(36,42,"How much can the signal reveal?",27,ink,weight=700),
        label(36,72,"Maximum accuracy for a binary Z forecast when the XY correlation is zero",18),
        f'<path d="{curve} L96,365 Z" fill="#e0f2ef"/>'
    ]
    for tick in range(50,61,2):
        yy = y(tick/100)
        out.extend([segment(96,yy,906,yy),label(78,yy+6,f"{tick}%",16,anchor="end")])
    for tick in (98,98.5,99,99.5,100):
        xx = x(tick/100)
        out.extend([segment(xx,115,xx,365),label(xx,394,f"{tick:g}%",16,anchor="middle")])
    out += [
        segment(96,115,96,365,ink),segment(96,365,906,365,ink),
        label(501,433,"X correlation of the pair",18,ink,"middle",600),
        f'<path d="{curve}" stroke="{teal}" stroke-width="4" fill="none"/>',
        label(149,317,"Within the bound",17,teal,weight=700),
    ]
    xm, xc, y0 = x(limit(.55)), x(.999), y(.55)
    pc = (1+sqrt(1-.999**2))/2
    out += [
        segment(xm,y0,xm,365,teal,1.5,"5,4"),
        segment(xc,y(pc),xc,y0,rust,1.7,"5,4"),
        segment(xm-140,y0+8,xm-14,y0+8,teal,1.5),
        label(xm-150,y0+13,"55% model",17,teal,"end",700),
        label(861,152,"55% at 99.9%",17,rust,"end",700),
        label(861,175,"exceeds the limit",16,rust,"end"),
        segment(xc,186,xc,y0-15,rust,1.5),
        segment(xc-8,y0-8,xc+8,y0+8,rust,3.5),segment(xc-8,y0+8,xc+8,y0-8,rust,3.5),
        label(xc-24,y(pc)+30,"52.24% limit",16,ink,"end",700),
        f'<circle cx="{xm:.2f}" cy="{y0:.2f}" r="7.5" fill="{teal}" stroke="white" stroke-width="2"/>',
        f'<circle cx="{xc:.2f}" cy="{y(pc):.2f}" r="7.5" fill="{ink}" stroke="white" stroke-width="2"/>',
        '</g></svg>'
    ]
    return "\n".join(out)+"\n"


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"results"/"forecast-limit.svg"
    path.write_text(render(),encoding="utf-8")
