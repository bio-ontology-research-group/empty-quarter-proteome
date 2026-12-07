import zipfile,xml.etree.ElementTree as ET,re
import pandas as pd
ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
def read_xlsx(path):
    z=zipfile.ZipFile(path);shared=[]
    if 'xl/sharedStrings.xml' in z.namelist():
        shared=[''.join(t.text or '' for t in s.iterfind('.//s:t',ns)) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    result={}
    for sheet in sorted(x for x in z.namelist() if re.match(r'xl/worksheets/sheet\d+.xml$',x)):
        rows=[]
        for row in ET.fromstring(z.read(sheet)).iterfind('.//s:row',ns):
            d={}
            for c in row.findall('s:c',ns):
                index=0
                for char in re.match('[A-Z]+',c.attrib['r'])[0]:index=index*26+ord(char)-64
                v=c.find('s:v',ns); value=v.text if v is not None else ''.join(t.text or '' for t in c.iterfind('.//s:t',ns))
                if c.attrib.get('t')=='s':value=shared[int(value)]
                d[index-1]=value
            if d:rows.append([d.get(i,'') for i in range(max(d)+1)])
        result[sheet]=rows
    return result
