"""Generate the illustration only. Requires reportlab 4.4."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
c=Canvas("array.pdf", pagesize=(442,145),invariant=1)
c.setTitle("An extremal array for six steps")
c.setAuthor("Yuteng Chen")
def ink(h):
    c.setFillColor(HexColor(h))
    c.setStrokeColor(HexColor(h))
def label(x,y,t,size=9,h="#153049",bold=False):
    ink(h)
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    c.drawString(x,y,t)
def pos(i,t):return (29+31*(i-1),30+17*t)
vertices={(i,t) for t in range(-1,6) for i in range(1,3+max(0,t))}
occ={(i,t) for i,t in vertices if (i+t)%2==0}
assert len(occ)==16 and (2,-1) not in occ
c.setLineWidth(0.8)
for i,t in sorted(vertices):
    for j,u,h in [(i,t+1,'#97acbc'),(i+1,t+2,'#dab384')]:
        if (j,u) in vertices:
            assert not ((i,t) in occ and (j,u) in occ)
            ink(h)
            c.line(*pos(i,t),*pos(j,u))
for i,t in sorted(vertices):
    ink('#007570' if (i,t) in occ else '#ffffff')
    c.setStrokeColor(HexColor('#007570' if (i,t) in occ else '#607e92'))
    c.circle(*pos(i,t),3.7,fill=1)
    if i==1:label(3,pos(i,t)[1]-3,str(t),8)
    if t==5:label(pos(i,t)[0]-2,131,str(i),8)
label(3,131,"t / i",8)
ink('#c6d4d9')
c.line(233,6,233,139)
label(248,119,'Unique maximum for F1',12,bold=True)
label(248,101,'Six steps   /   16 occupied sites',10,'#007570',True)
for k,t in enumerate(['The first two columns contribute 7.', 'The remaining columns contribute', '3 + 2 + 2 + 1 + 1 = 9.']):
    label(248,80-13*k,t)
for k,(t,h) in enumerate([('Vertical exclusion','#607e92'),('Shifted exclusion','#b47833')]):
    ink(h)
    c.setLineWidth(1.35)
    c.line(248,32-15*k,265,32-15*k)
    label(271,29-15*k,t,8.5)
c.showPage()
c.save()
