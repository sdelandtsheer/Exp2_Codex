"""Verify bibliographic records used in the revision. Retain DOI metadata locally."""
from pathlib import Path
import ssl,certifi,urllib.request,json,html,re,csv
C=Path("citations")
C.mkdir(exist_ok=True)
for k,doi in [('B6','10.26508/lsa.202603923'),('MLT','10.1186/s13059-025-03821-1'),('PSG','10.1186/s13059-026-03944-z'),('TSC','10.1038/s41467-024-45669-2'),('UM','10.1093/nar/gky677')]:
    p=C/(k+'.json')
    try:
        if not p.exists():p.write_bytes(urllib.request.urlopen('https://api.crossref.org/works/'+doi,context=ssl.create_default_context(cafile=certifi.where()),timeout=18).read())
        m=json.loads(p.read_bytes())['message']
        assert m['DOI'].lower()==doi.lower()
        print(k,m['title'][0],m['published'],m.get('volume'),m.get('page'),m.get('article-number'),m['author'][0]['family'])
    except Exception as e: print(k,repr(e))

