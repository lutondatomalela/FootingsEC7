"""Esquemas vetoriais em escala relativa; sem representação de armaduras."""
from html import escape
from math import cos, sin, pi

REPOSITORY='https://github.com/lutondatomalela/FootingsEC7'

def geometry_drawing(g):
    """Coordenadas locais da base e apoios; desenho de planta e corte genérico."""
    from reportlab.graphics.shapes import Drawing, Rect, Circle, Polygon, String, Line
    from reportlab.lib.colors import HexColor, white
    from .wall_geometry import wall_rectangle
    d=Drawing(450,180); ink=HexColor('#233b50'); fill=HexColor('#e5edf2'); support=HexColor('#8298aa')
    scale=min(205/g.B,115/g.L); cx,cy=124,91
    def xy(x,y):return cx+x*scale,cy+y*scale
    def label(x,y,t,size=8):d.add(String(x,y,t,fontName='Courier',fontSize=size,fillColor=ink))
    def rect(x,y,b,l,color):
        px,py=xy(x-b/2,y-l/2);d.add(Rect(px,py,b*scale,l*scale,fillColor=color,strokeColor=ink,strokeWidth=.7))
    rect(0,0,g.B,g.L,fill)
    if hasattr(g,'column_offset_x'):
        shapes=[(g.column_offset_x,g.column_offset_y,g.bx,g.ly,g.column_shape)]
    else:
        shapes=[(p.x,p.y,p.bx,p.ly,p.shape) for p in g.supports]
    for x,y,b,l,shape in shapes:
        if shape=='circular':d.add(Circle(*xy(x,y),b*scale/2,fillColor=support,strokeColor=ink,strokeWidth=.7))
        else:rect(x,y,b,l,support)
    if hasattr(g,'walls'):
        for w in g.walls:
            points=[v for x,y in wall_rectangle(w) for v in xy(x,y)];d.add(Polygon(points,fillColor=support,strokeColor=ink,strokeWidth=.5))
        if g.kind=='strip' and not g.walls:rect(g.wall_x,g.wall_y,g.wall_thickness,g.effective_wall_length,support)
    label(15,166,'PLANTA — eixos locais',10);label(15,12,f'B={g.B:.3f} m   L={g.L:.3f} m');
    # dimensionamento gráfico: base, não inventar altura do pilar/parede.
    bx,by=xy(-g.B/2,-g.L/2); d.add(Line(bx,by-8,bx+g.B*scale,by-8,strokeColor=ink,strokeWidth=.5));
    for x in (bx,bx+g.B*scale):d.add(Line(x,by-11,x,by-5,strokeColor=ink,strokeWidth=.5))
    d.add(Line(bx-8,by,bx-8,by+g.L*scale,strokeColor=ink,strokeWidth=.5))
    for y in (by,by+g.L*scale):d.add(Line(bx-11,y,bx-5,y,strokeColor=ink,strokeWidth=.5))
    label(255,166,'CORTE — espessura',10)
    ss=min(150/g.B,70/g.h); x0=270;y0=68
    d.add(Rect(x0,y0,g.B*ss,g.h*ss,fillColor=fill,strokeColor=ink,strokeWidth=.7));
    label(255,40,f'h={g.h:.3f} m');label(255,25,f'D={g.D:.3f} m');
    label(255,12,'Sem pormenores de armadura',7)
    return d

def geometry_svg(g):
    from reportlab.graphics import renderSVG
    import re
    raw=renderSVG.drawToString(geometry_drawing(g))
    return '<figure style="margin:12px 0">'+raw[raw.index('<svg'):].replace('</svg>','</svg>',1)+'</figure>'

def footer_html(result):
    return '<footer style="margin-top:24px;border-top:1px solid #aaa;padding-top:6px;font-size:10px;display:flex;justify-content:space-between"><a style="color:inherit;text-decoration:none" href="'+REPOSITORY+'">FootingsEC7</a><span>'+escape(result.calculated_at)+'</span></footer>'

def pdf_footer(canvas, result, left, right, y, font='Courier'):
    canvas.saveState();canvas.setFont(font,7)
    name='FootingsEC7';canvas.drawString(left,y,name)
    canvas.linkURL(REPOSITORY,(left,y-2,left+canvas.stringWidth(name,font,7),y+8),relative=0,thickness=0)
    canvas.drawRightString(right,y,result.calculated_at);canvas.restoreState()
