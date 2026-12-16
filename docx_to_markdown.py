import sys, zipfile
from xml.etree import ElementTree as ET
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
root=ET.fromstring(zipfile.ZipFile(sys.argv[1]).read('word/document.xml').decode('utf8'))
def runtext(p):
    out=[]
    for r in p.iter(W+'r'):
        rpr=r.find(W+'rPr'); it = rpr is not None and rpr.find(W+'i') is not None
        bd = rpr is not None and rpr.find(W+'b') is not None
        t=''.join(e.text or '' for e in r.iter(W+'t'))
        if not t: continue
        out.append(f"*{t}*" if it else (f"**{t}**" if bd else t))
    return ''.join(out)
for el in root.iter():
    if el.tag==W+'p':
        pr=el.find(W+'pPr'); st=pr.find(W+'pStyle') if pr is not None else None
        txt=runtext(el)
        if st is not None and st.attrib[W+'val'].startswith('Heading'):
            lvl=st.attrib[W+'val'][-1]
            print('\n'+'#'*(int(lvl)+1)+' '+txt.replace('**','')+'\n')
        elif txt.strip():
            print(txt+'\n')
    elif el.tag==W+'tbl':
        rows=list(el.iter(W+'tr'))
        for i,r in enumerate(rows):
            cells=[runtext(c).replace('**','') for c in r.iter(W+'tc')]
            print('| '+' | '.join(cells)+' |')
            if i==0: print('|'+'|'.join(['---']*len(cells))+'|')
        print()
