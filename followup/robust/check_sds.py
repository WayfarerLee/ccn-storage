"""Offline consistency checks. No downloads. No validation of chemical truth."""
from pathlib import Path
from collections import Counter
from urllib.parse import urlsplit
import csv,re
D=Path(__file__).resolve().parent
def need(ok,reason):
 if not ok: raise ValueError(reason)
def rows(file,key):
 result={}
 with (D/file).open(encoding="utf8",newline="") as fp:
  for item in csv.DictReader(fp):
   k=item[key]
   need(k not in result and None not in item and None not in item.values(),k)
   need(urlsplit(item['url']).scheme=='https' and urlsplit(item['url']).hostname, k)
   need(all(v and v[0] not in '=+-@' for field,v in item.items() if not field.startswith('pdf_')),k)
   result[k]=item
 return result
def check():
 r=rows('sds_products.csv','evidence')
 refs=rows('sds_references.csv','key')
 need(set(r)=={f'G{n}' for n in range(1,7)}|{f'N{n}' for n in range(1,6)},'keys')
 need(len(refs)==18 and len({v['url'] for v in refs.values()})==18,'references')
 need(Counter(a['capture'] for a in r.values())=={'direct_pdf':6,'indexed_pdf_403':3,'earlier_indexed_pdf':1,'model_html':1},'capture')
 need(len({x['url'] for x in r.values() if x['kind']=='product'})==9,'products')
 need(r['N3']['url']==r['N5']['url'] and r['N3']['edition']!=r['N5']['edition'],'two revisions')
 need('이하' in r['N5']['sec3_composition'] and '이하' not in r['N3']['sec3_composition'],'percentage limits')
 for k,v in r.items():
  need(v['id']==('T0599' if k[0]=='G' else 'T0749'),k)
  need(v['kind']==('model' if k=='G6' else 'product'),k)
  need(v['sec14_UN']=={'N1':'2318','N2':'2318','N3':'2949','N4':'2922','N5':'2949','G1':'2927','G2':'2922','G3':'1760','G4':'2927','G5':'2927','G6':'2922'}[k],k)
  places=v['pages_1_3_9_10_14'].split('|')
  need(len(places)==5,k+' source positions')
  if v['capture']=='direct_pdf':
   need(re.fullmatch('[a-f0-9]{64}',v['pdf_sha256']) and int(v['pdf_bytes'])>0,k)
   need(all(1<=int(p)<=int(v['pdf_pages']) for s in places for p in s.split('~')),k)
  else:
   need(not any(v[x] for x in ['pdf_sha256','pdf_pages','pdf_bytes']),k)
 for k,i in [('C1','8707'),('C2','7784'),('C3','4498')]:
  need(refs[k]['url']=='https://cameochemicals.noaa.gov/chemical/'+i,k)
 print('PASS 9 products, 10 SDS editions, 1 government model, 18 references. Offline metadata only.')
if __name__=='__main__':
 check()
