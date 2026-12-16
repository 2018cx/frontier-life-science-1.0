"""Minimal EMF parser for the embedded GraphPad Prism vector figures."""
import struct, json, os, re
from collections import defaultdict

def parse_emf(path):
    b=open(path,'rb').read(); pos=0
    objects={}; current_pen=None; current_brush=None; current_text_color=None
    events=[]; paths=[]; path=[]; texts=[]
    while pos+8<=len(b):
        typ,size=struct.unpack_from('<II',b,pos); payload=b[pos+8:pos+size]
        if size<8 or pos+size>len(b): break
        if typ==38: # CREATEPEN
            try:
                handle,style=struct.unpack_from('<II',payload,0); w,h=struct.unpack_from('<ii',payload,8); color=struct.unpack_from('<I',payload,16)[0]
                objects[handle]={'type':'pen','style':style,'width':(w,h),'color':color}
            except Exception as e: objects['err'+str(pos)]=repr(e)
        elif typ==39: # CREATEBRUSHINDIRECT
            try:
                handle,style=struct.unpack_from('<II',payload,0); color=struct.unpack_from('<I',payload,8)[0]; hatch=struct.unpack_from('<I',payload,12)[0]
                objects[handle]={'type':'brush','style':style,'color':color,'hatch':hatch}
            except Exception as e: objects['err'+str(pos)]=repr(e)
        elif typ==37: # SELECTOBJECT
            handle=struct.unpack_from('<I',payload,0)[0]
            obj=objects.get(handle)
            if obj and obj['type']=='pen': current_pen=handle
            elif obj and obj['type']=='brush': current_brush=handle
            events.append(('select',pos,handle,obj))
        elif typ==24: # SETTEXTCOLOR
            current_text_color=struct.unpack_from('<I',payload,0)[0]
        elif typ==27: # MOVETOEX
            x,y=struct.unpack_from('<ii',payload,0)
            if path: paths.append(path)
            path=[{'op':'M','x':x,'y':y,'pos':pos,'pen':current_pen,'brush':current_brush,'text_color':current_text_color}]
        elif typ==54: # LINETO
            x,y=struct.unpack_from('<ii',payload,0)
            path.append({'op':'L','x':x,'y':y,'pos':pos,'pen':current_pen,'brush':current_brush,'text_color':current_text_color})
        elif typ==86: # POLYGON16
            if path: paths.append(path); path=[]
            n=struct.unpack_from('<I',payload,16)[0]; pts=[struct.unpack_from('<hh',payload,20+4*i) for i in range(n)]
            paths.append([{'op':'P','x':x,'y':y,'pos':pos,'pen':current_pen,'brush':current_brush,'text_color':current_text_color} for x,y in pts])
        elif typ==87: # POLYLINE16
            if path: paths.append(path); path=[]
            n=struct.unpack_from('<I',payload,16)[0]; pts=[struct.unpack_from('<hh',payload,20+4*i) for i in range(n)]
            paths.append([{'op':'P','x':x,'y':y,'pos':pos,'pen':current_pen,'brush':current_brush,'text_color':current_text_color} for x,y in pts])
        elif typ==84: # EXTTEXTOUTW
            try:
                ref=struct.unpack_from('<ii',payload,28); chars=struct.unpack_from('<I',payload,36)[0]; off=struct.unpack_from('<I',payload,40)[0]
                s=b[pos+off:pos+off+chars*2].decode('utf-16le','replace')
                texts.append({'pos':pos,'ref':ref,'text':s,'color':current_text_color})
            except Exception as e: texts.append({'pos':pos,'error':repr(e)})
        elif typ==14:
            if path: paths.append(path); path=[]
        pos+=size
    if path: paths.append(path)
    return {'objects':objects,'paths':paths,'texts':texts,'bytes':len(b)}

if __name__=='__main__':
 import sys
 for f in sys.argv[1:]:
  j=parse_emf(f); print(f,'objects',len(j['objects']),'paths',len(j['paths']),'texts',len(j['texts']))
  for k,v in list(j['objects'].items())[:30]: print(k,v)
  for i,p in enumerate(j['paths']):
   if any(q['op']=='P' for q in p) or (len(p)>1 and p[0]['pos']>9000 and p[0]['pos']<17000):
    print(i,p[0]['pos'],len(p),[(q['op'],q['x'],q['y'],q['pen'],q['brush']) for q in p[:4]])
