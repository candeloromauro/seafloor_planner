#!/usr/bin/env python3
"""Create the proposed survey-planning workflow as editable SVG and vector PDF.

Run with Python and reportlab installed, optionally supplying an output directory.
The manuscript's LaTeX sources are not modified by this figure generator.
"""
from pathlib import Path
import argparse
import math
import xml.etree.ElementTree as ET
from reportlab.graphics.shapes import Drawing, Group, Rect, String, Path as ShapePath, Polygon, Line
from reportlab.graphics import renderPDF, renderSVG
from reportlab.lib.colors import HexColor, Color
from reportlab.pdfbase.pdfmetrics import stringWidth

WIDTH, HEIGHT, SCALE = 1000, 1280, 0.54
INK = '#203B4D'
BODY = '#425563'
LINE = '#526977'
TEAL = '#167579'
AMBER = '#A16625'
BLUE = '#38638C'
WHITE = '#FFFFFF'
INPUT_FILL = '#F2F5F7'
PLAN_FILL = '#F5FAFB'
HUMAN_FILL = '#FFF4E6'
OUTPUT_FILL = '#EDF6F6'


def make_drawing():
    drawing = Drawing(WIDTH, HEIGHT)
    drawing.add(Rect(0, 0, WIDTH, HEIGHT, fillColor=HexColor(WHITE), strokeColor=None))

    def label(text, x, y, size=20, color=BODY, bold=False, anchor='middle', max_width=None):
        font = 'Helvetica-Bold' if bold else 'Helvetica'
        measured = stringWidth(text, font, size)
        if max_width is not None:
            assert measured <= max_width, f'Text too wide ({measured:.1f} > {max_width}): {text}'
        drawing.add(String(x, HEIGHT-y, text, fontName=font, fontSize=size,
                           fillColor=HexColor(color), textAnchor=anchor))

    def box(x, y, w, h, title, lines, fill=PLAN_FILL, stroke=TEAL,
            title_size=25, body_size=20, title_y=32, body_y=61, body_gap=24):
        drawing.add(Rect(x, HEIGHT-y-h, w, h, rx=7, ry=7,
                         fillColor=HexColor(fill), strokeColor=HexColor(stroke),
                         strokeWidth=1.7))
        label(title, x+w/2, y+title_y, size=title_size, color=INK, bold=True, max_width=w-30)
        for i, text in enumerate(lines):
            label(text, x+w/2, y+body_y+i*body_gap, size=body_size, max_width=w-28)

    def route(points, color=LINE, width=2.2, dash=None, arrow=True):
        path = ShapePath()
        path.moveTo(points[0][0], HEIGHT-points[0][1])
        for x,y in points[1:]:
            path.lineTo(x, HEIGHT-y)
        path.strokeColor = HexColor(color)
        path.strokeWidth = width
        path.fillColor = None
        path.strokeLineCap = 1
        path.strokeLineJoin = 1
        if dash:
            path.strokeDashArray = dash
        drawing.add(path)
        if arrow:
            x0,y0=points[-2]
            x1,y1=points[-1]
            length=math.hypot(x1-x0,y1-y0)
            assert length > 0
            ux,uy=(x1-x0)/length,(y1-y0)/length
            back_x,back_y=x1-11*ux,y1-11*uy
            half=4.8
            coords=[x1,HEIGHT-y1,
                    back_x-half*uy,HEIGHT-(back_y+half*ux),
                    back_x+half*uy,HEIGHT-(back_y-half*ux)]
            drawing.add(Polygon(coords,fillColor=HexColor(color),strokeColor=None))

    label('Task-driven seafloor survey planning',500,39,size=30,color=INK,bold=True,max_width=940)
    label('Proposed workflow',500,69,size=21,color=BODY)

    # Requirements and models are shared inputs to the entire planning process.
    box(30,100,300,110,'Mapping requirements',
        ['Tasks and target surfaces','Product acceptance criteria'],
        fill=INPUT_FILL,stroke=LINE,title_size=23,body_y=62)
    box(350,100,300,110,'Terrain representation',
        ['Prior bathymetry','Regions and compact features'],
        fill=INPUT_FILL,stroke=LINE,title_size=23,body_y=62)
    box(670,100,300,110,'Vehicle / sensor models',
        ['Geometry and motion limits','Acquisition characteristics'],
        fill=INPUT_FILL,stroke=LINE,title_size=23,body_y=62)
    route([(180,210),(180,234),(820,234),(820,210)],width=1.9,arrow=False)
    route([(500,210),(500,270)],width=2.2)

    # Offline candidate generation and operator-centered decision process.
    box(235,270,530,88,'Generate survey alternatives',
        ['Uniform, selective and regional patterns'])
    box(235,390,530,105,'Build routes and motion references',
        ['Turns, transfers and Fermat transitions',
         'Timing and vehicle / payload references'])
    box(235,530,530,105,'Evaluate candidate plans',
        ['Acquisition quality, motion and clearance',
         'Mission time, energy and unknown areas'])
    box(235,670,530,85,'Compare survey alternatives',
        ['Predicted benefits, costs and limitations'])
    box(235,790,530,85,'Review and select a mission',
        ['Operator review in MB-System'],fill=HUMAN_FILL,stroke=AMBER)
    for start,end in [(358,390),(495,530),(635,670),(755,790)]:
        route([(500,start),(500,end)])

    # Both iterations return to generation so revised plans are reconstructed
    # and reassessed before operator selection.
    route([(235,582),(55,582),(55,314),(235,314)],color=TEAL,dash=[7,5])
    label('Evaluation',145,419,size=21,color=TEAL,bold=True,max_width=172)
    label('feedback',145,444,size=21,color=TEAL,bold=True,max_width=172)
    label('Refine patterns',145,476,size=20,color=BODY,max_width=172)
    label('and connections',145,500,size=20,color=BODY,max_width=172)

    route([(765,832),(945,832),(945,314),(765,314)],color=AMBER,dash=[7,5])
    label('Operator',855,535,size=21,color=AMBER,bold=True,max_width=172)
    label('revision',855,560,size=21,color=AMBER,bold=True,max_width=172)
    label('Preferences',855,592,size=20,color=BODY,max_width=172)
    label('and route edits',855,616,size=20,color=BODY,max_width=172)

    # The selected route can be exchanged as a waypoint mission or used as
    # the continuous geometric/speed reference of a feedback guidance system.
    route([(500,875),(500,930)],arrow=False)
    route([(210,970),(210,930),(735,930)],arrow=False)
    route([(210,930),(210,970)])
    route([(735,930),(735,970)])
    label('Mission outputs',50,951,size=20,color=BODY,bold=True,anchor='start',max_width=160)
    box(50,970,320,100,'Waypoint output',
        ['Waypoints, speeds and metadata','For the mission executive'],
        fill=OUTPUT_FILL,stroke=TEAL,title_size=24,body_size=19,body_y=60,body_gap=23)
    box(530,970,410,100,'Continuous guidance',
        ['Selected path and speed profile','Vehicle / payload reference mapping'],
        fill=OUTPUT_FILL,stroke=TEAL,title_size=24,body_size=20,body_y=60,body_gap=23)

    # Execution feedback is separate from offline planning iterations.
    box(530,1158,410,92,'Vehicle execution',
        ['Control, motion and navigation'],
        fill=INPUT_FILL,stroke=BLUE,title_size=24,body_size=20,body_y=64)
    route([(735,1070),(735,1158)],color=BLUE)
    label('Velocity',754,1110,size=20,color=BLUE,anchor='start',max_width=170)
    label('references',754,1134,size=20,color=BLUE,anchor='start',max_width=170)
    route([(530,1204),(440,1204),(440,1020),(530,1020)],color=BLUE)
    label('Navigation feedback',420,1110,size=20,color=BLUE,bold=True,anchor='end',max_width=245)
    label('Estimated pose',420,1138,size=20,color=BODY,anchor='end',max_width=245)
    label('and velocity',420,1162,size=20,color=BODY,anchor='end',max_width=245)

    output=Drawing(WIDTH*SCALE,HEIGHT*SCALE)
    group=Group()
    for item in drawing.contents:
        group.add(item)
    group.scale(SCALE,SCALE)
    output.add(group)
    return output


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parent)
    args=parser.parse_args()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    drawing=make_drawing()
    base=args.output_dir/'planning_workflow'
    renderPDF.drawToFile(drawing,str(base.with_suffix('.pdf')),title='Proposed task-driven seafloor survey planning workflow',author='')
    renderSVG.drawToFile(drawing,str(base.with_suffix('.svg')))
    svg_path=base.with_suffix('.svg')
    ET.register_namespace('','http://www.w3.org/2000/svg')
    svg=ET.fromstring(svg_path.read_text())
    title=ET.Element('{http://www.w3.org/2000/svg}title')
    title.text='Proposed task-driven seafloor survey planning workflow'
    desc=ET.Element('{http://www.w3.org/2000/svg}desc')
    desc.text=('Mapping requirements, terrain and vehicle/sensor models feed generation of candidate surveys, '
               'complete routes and motion references, acquisition and mission evaluation, comparison, and operator selection. '
               'Evaluation and operator revision return to candidate generation. The selected mission produces waypoint '
               'output or feeds continuous guidance, with velocity references and a separate navigation feedback loop.')
    svg.insert(0,title)
    svg.insert(1,desc)
    svg_path.write_bytes(ET.tostring(svg,encoding='utf-8',xml_declaration=True))
    print(base.with_suffix('.pdf'))
    print(base.with_suffix('.svg'))

if __name__=='__main__':
    main()
