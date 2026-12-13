"""Render the measured difference stamps and conditional cycle-count weights to SVG."""
from roman_lmc_180283_review import cached,load
import numpy as np
import xml.etree.ElementTree as ET

def graph():
    fig=ET.Element('svg',xmlns='http://www.w3.org/2000/svg',width='1040',height='826',viewBox='0 0 1040 826',role='img')
    ET.SubElement(fig,'title').text='Roman 180283. Phased residuals and alias sensitivity.'
    def rect(x,y,w,h,color):
        ET.SubElement(fig,'rect',x=str(x),y=str(y),width=str(w),height=str(h),fill=color)
    def label(x,y,text,size=15,color='#bdcfe4',align='start'):
        attr={'x':str(x),'y':str(y),'fill':color,'font-family':'system-ui, sans-serif',
              'font-size':str(size),'text-anchor':align}
        ET.SubElement(fig,'text',attrib=attr).text=text
    rect(0,0,1040,826,'#0c1726')
    label(40,48,'WFI09-180283   /   Where does the light vary?',29,'#ffffff')
    label(40,79,'Each panel spans 25 × 25 detector pixels. The rings mark the target and two Gaia neighbors.')
    for i,txt in enumerate(['Median flux','In phase','In quadrature']):
        label(291+i*268,115,txt,17,'#ffffff','middle')
    for row,d in enumerate(['WFI09','WFI08']):
        top=130+224*row
        a=cached('difference_'+d)
        p=load('dia')[d]
        label(34,top+74,d,20,'#ffffff')
        label(34,top+101,'Offset')
        label(34,top+125,f"{p['radial_px']:.3f} px",18,'#fedb91')
        offset=np.array(load(d+'_geometry')['offsets'])+p['ref_xy']
        for i,im in enumerate([a['median'],*a['maps'][0]]):
            crop=im[4:29,4:29]
            left=191+268*i
            scale=im[16,16] if i==0 else abs(a['maps'][0,0,16,16])
            for (y,x),val in np.ndenumerate(crop):
                if not np.isfinite(val):color='#716a78'
                else:
                    r=np.clip(np.arcsinh(abs(val/scale)*8)/np.arcsinh(8),0,1)
                    base=np.array([17,32,50])
                    hi=np.array([238,241,249] if not i else ([255,174,83] if val>0 else [68,177,255]))
                    color='#%02x%02x%02x'%tuple(np.rint(base*(1-r)+hi*r).astype(int))
                rect(left+x*8,top+(24-y)*8,8.1,8.1,color)
            for j,(x,y) in enumerate(offset):
                ET.SubElement(fig,'circle',cx=str(left+100+8*x),cy=str(top+100-8*y),r=str(21 if j==0 else 14),
                    fill='none',stroke='#78f2c9' if not j else '#f4f5fa',**{'stroke-width':'1.3'})
    label(40,592,'Green ring = target. Orange and blue = positive and negative fitted flux. Gray = unavailable pixels.',14)
    label(40,614,'Asinh display. Both phase components share the central in-phase scale within each detector.',14)
    label(40,656,'Cycle-count weights by extraction',21,'#ffffff')
    bayes=load('bayes')
    for j in range(6):label(284+122*j,684,f'{j-2:+d} cycles',14,'#bdcfe4','middle')
    for i,(arm,txt) in enumerate([('primary','Primary'),('r25','Both 2.5 px'),('exclude8','Strict mask')]):
        y=711+i*33
        label(40,y,txt,16,'#ffffff')
        for j,k in enumerate(bayes[arm+'_default']):
            x=284+j*122
            rect(x-57,y-21,114,28,'#162c42')
            rect(x-57,y-21,k['weight']*114,28,'#216458')
            label(x,y,'<0.1%' if k['weight']<.001 else f"{100*k['weight']:.1f}%",15,'#ffffff','middle')
    print(ET.tostring(fig,encoding='unicode'))
if __name__=='__main__':
    graph()
