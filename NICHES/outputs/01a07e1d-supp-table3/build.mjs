import fs from 'node:fs/promises';
import {Workbook, SpreadsheetFile} from '@oai/artifact-tool';
const root='F:/Final Article Files/NICHES';
const out=root+'/outputs/01a07e1d-supp-table3';
const wb=Workbook.create();
for(const [tab,dir,file] of [
 ['S3A_CtS','CtS','SuppTable3A_CtS_DE_LR_pairs_CtS.mark.df_03_09_2026.csv'],
 ['S3B_StC','StC','SuppTable3B_StC_DE_LR_pairs_StC.mark.df_03_09_2026.csv'],
 ['S3C_CtC','CtC','SuppTable3C_CtC_DE_LR_pairs_CtC.mark.df_03_09_2026.csv']]){
 const imported=await Workbook.fromCSV(await fs.readFile(`${root}/${dir}/${file}`,'utf8'),{sheetName:tab});
 const data=imported.worksheets.getItemAt(0).getUsedRange().values;
 const cols=data[0].length;
 const numeric=data[0].map((h,i)=>['p_val','avg_log2FC','pct.1','pct.2','p_val_adj','ratio'].includes(h)?i:-1).filter(i=>i>=0);
 for(let r=1;r<data.length;r++) for(const c of numeric) if(data[r][c]!=='' && data[r][c]!==null && Number.isFinite(Number(data[r][c]))) data[r][c]=Number(data[r][c]);
 const s=wb.worksheets.add(tab);
 s.getRangeByIndexes(0,0,data.length,cols).values=data;
 const range=s.getRangeByIndexes(0,0,data.length,cols);
 range.format.font={name:'Arial',size:11};
 range.format.rowHeight=16;
 range.setNumberFormat('General');
 const widths=data[0].map((h,c)=>c===0?35:numeric.includes(c)?23:36);
 widths.forEach((w,c)=>s.getRangeByIndexes(0,c,data.length,1).format.columnWidth=w);
 s.getRangeByIndexes(0,0,1,cols).format={fill:'#E8EDF2',font:{name:'Arial',size:11,bold:true},rowHeight:30,wrapText:true};
 s.freezePanes.freezeRows(1);
 s.getRangeByIndexes(1,1,data.length-1,1).setNumberFormat('0.00000000000000E+00');
 s.getRangeByIndexes(1,data[0].indexOf('p_val_adj'),data.length-1,1).setNumberFormat('0.00000000000000E+00');
 const actual=range.values;
 if(JSON.stringify(actual)!==JSON.stringify(data)) throw Error('Data mismatch '+tab);
 console.log(tab+': '+(data.length-1)+' rows; all values verified');
 console.log((await wb.inspect({kind:'table',range:tab+'!A1:D3',tableMaxRows:3,tableMaxCols:4,maxChars:1200})).ndjson);
 const preview=await wb.render({sheetName:tab,range:'A1:F5',scale:1,format:'png'});
 await fs.writeFile(out+'/'+tab+'.png',new Uint8Array(await preview.arrayBuffer()));
}
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:10},maxChars:1000})).ndjson);
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/Supplementary_Table_S3_assay_tabs.xlsx');
