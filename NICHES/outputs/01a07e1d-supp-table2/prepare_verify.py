import csv,json,pathlib,sys,math
root=pathlib.Path('F:/Final Article Files')
out=root/'NICHES/outputs/01a07e1d-supp-table2'
specs=[('S2A_AMIT','AMIT/DEG/SuppTable2A_AMIT_Myeloid_DEGs_filtered.csv',','),('S2B_LAF','LAFYATIS/DEG/SuppTable2B_LAF_Concatenated_Myeloid_DEGs_filtered.csv',';'),('S2C_ODELL','ODELL/DEG/SuppTable2C_ODELL_Concatenated_Myeloid_DEGs_filtered.csv',';')]
numeric={'p_val_adj','avg_log2FC','pct.1','pct.2','ratio'}
datasets=[]
for name,path,sep in specs:
 with (root/path).open(encoding='utf-8-sig',newline='') as f: rows=list(csv.reader(f,delimiter=sep))
 for row in rows[1:]:
  for c,h in enumerate(rows[0]):
   if h in numeric and row[c]:
    try: value=float(row[c].replace(',','.') if sep==';' else row[c])
    except ValueError: continue
    if math.isfinite(value): row[c]=value
 datasets.append({'name':name,'rows':rows})
if len(sys.argv)==1:
 (out/'data.json').write_text(json.dumps(datasets,ensure_ascii=False),encoding='utf-8')
 for d in datasets: print(d['name'],len(d['rows'])-1,'rows')
else:
 import openpyxl,itertools
 wb=openpyxl.load_workbook(out/'Supplementary_Table_S2.xlsx',read_only=True)
 assert wb.sheetnames==[d['name'] for d in datasets]
 for d in datasets:
  differences=0; rounding=0; cells=0
  for src,dst in itertools.zip_longest(d['rows'],wb[d['name']].iter_rows(values_only=True)):
   assert src is not None and dst is not None
   assert len(src)==len(dst)
   for a,b in zip(src,dst):
    cells+=1
    if a==b or a=='' and b is None: continue
    if isinstance(a,float) and isinstance(b,(float,int)) and math.isclose(a,b,rel_tol=1e-14,abs_tol=0): rounding+=1
    else: differences+=1
  print(d['name'],cells,'cells checked;',differences,'differences;',rounding,'floating-point rounding differences')
  assert differences==0
