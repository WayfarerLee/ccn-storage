"""Optional structural cross-check with RDKit 2026.03.6. Candidates only."""
from pathlib import Path
import csv,sys
from rdkit import Chem
# Rules fixed before consulting the earlier assignments. Structure cannot
# determine oxidizing strength, product stabilization or field conditions.
TESTS={
 3:'[#6]C(=O)[OH1]',4:'[C;X4]-[OH1]',5:'[CX3H1](=O)[#6]',6:'C(=O)[N;X3]',
 7:'[N+0;X3;!$(N-[C,S,P]=[O,S]);!$(N-c);!$(N-N)]-[C;X4]',
 8:'[#6]N=N[#6]',12:'N-C(=S)-S',13:'[C](=O)([O]-[#6;!$([#6]=O)])-[#6]',
 14:'[#6;!$([#6]=O)]-[OX2]-[#6;!$([#6]=O)]',17:'[C]-[Cl,Br,I]',18:'N=C=[O,S]',
 19:'[#6][CX3](=O)[#6]',20:'[$([#6][SH1]),$([#6]S[#6]),$([#6]SS[#6])]',
 26:'[#6]C#N',30:'[#6]-O-O',31:'c[OH1]',32:'[#6]S(=O)(=O)[O-]',
 37:'C(=O)OC(=O)',47:'[#6]-F',58:'[Si]-O-[Si]',62:'[O-]C(=O)[O-]',
 64:'[#6]C#C[#6]',65:'C=C-C=C',68:'[N;X3;+0;!$(N-C=O)]-c',
 69:'[O-][N+](=O)[O-]',71:'[CH2]=[C;X3]-C(=O)-O',73:'[NX4+]([#6])([#6])([#6])[#6]'}
COMPILED={k:Chem.MolFromSmarts(q) for k,q in TESTS.items()}
def detect(smiles):
 m=Chem.MolFromSmiles(smiles)
 if m is None:raise ValueError(smiles)
 def has(q):return m.HasSubstructMatch(Chem.MolFromSmarts(q))
 hits={k for k,q in COMPILED.items() if m.HasSubstructMatch(q)}
 if has('[#6]-O-[B,P](~[O,S])~[O,S]'):hits.add(13)
 tags=set()
 if has('c1ccccc1'):tags.add('benzene')
 if has('C=C'):tags.add('C=C')
 if has('[Si]-O-[#6]'):tags.add('Si-O-C')
 if has('[Sn]-[#6]'):tags.add('Sn-C')
 if has('[CH2]=C-C(=O)N'):tags.add('vinylamide')
 if all(a.GetAtomicNum() in (1,6) for a in m.GetAtoms()):
  hits.add(16 if 'benzene' in tags else (28 if 'C=C' in tags else 29))
 return hits,tags
def trace(rows):
 for r in rows:
  hits,tags=detect(r['smiles'])
  yield [r['code'],';'.join(map(str,sorted(hits))),';'.join(sorted(tags))]
if __name__=='__main__':
 import io
 root=Path(__file__).resolve().parent
 if len(sys.argv)==3:
  with open(sys.argv[1],encoding='utf-8-sig') as inp,open(sys.argv[2],'w',encoding='utf8',newline='') as f:
   w=csv.writer(f);w.writerow(['code','detected','features']);w.writerows(trace(csv.DictReader(inp)))
 else:
  rows=list(csv.DictReader((root/'structures.csv').open(encoding='utf8')))
  assert len(rows)==208 and list(trace(rows))==[[r['code'],r['detected'],r['features']] for r in rows]
  print('PASS: 208 structure screens. This does not check chemical validity or product identity.')
