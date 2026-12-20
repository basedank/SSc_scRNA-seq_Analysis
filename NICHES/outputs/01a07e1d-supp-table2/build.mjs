import fs from 'node:fs/promises';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const out='F:/Final Article Files/NICHES/outputs/01a07e1d-supp-table2';
const data=JSON.parse(await fs.readFile(out+'/data.json','utf8'));
const wb=Workbook.create();
for(const {name,rows} of data){
 const s=wb.worksheets.add(name), n=rows.length,c=rows[0].length;
 const all=s.getRangeByIndexes(0,0,n,c); all.values=rows;
 all.format.font={name:'Arial',size:11};all.format.rowHeight=16;all.setNumberFormat('General');
 rows[0].forEach((h,i)=>{s.getRangeByIndexes(0,i,n,1).format.columnWidth=h==='CellType'?32:24;});
 s.getRangeByIndexes(0,0,1,c).format={fill:'#E8EDF2',font:{name:'Arial',size:11,bold:true},rowHeight:30,wrapText:true};
 s.getRangeByIndexes(1,rows[0].indexOf('p_val_adj'),n-1,1).setNumberFormat('0.00000000000000E+00');
 s.freezePanes.freezeRows(1);
 if(JSON.stringify(all.values)!==JSON.stringify(rows)) throw Error(name+' mismatch');
 console.log((await wb.inspect({kind:'table',range:name+'!A1:D3',tableMaxRows:3,tableMaxCols:4,maxChars:700})).ndjson);
 const p=await wb.render({sheetName:name,range:'A1:'+String.fromCharCode(64+c)+'5',scale:1,format:'png'});
 await fs.writeFile(out+'/'+name+'.png',new Uint8Array(await p.arrayBuffer()));
}
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!',options:{useRegex:true,maxResults:10},maxChars:500})).ndjson);
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/Supplementary_Table_S2.xlsx');
