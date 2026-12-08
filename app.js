'use strict';
const $ = id => document.getElementById(id);
let records = [], activeIndex = 0, lastAnalyses = [];
const CODONS = {
TTT:'F',TTC:'F',TTA:'L',TTG:'L',TCT:'S',TCC:'S',TCA:'S',TCG:'S',TAT:'Y',TAC:'Y',TAA:'*',TAG:'*',TGT:'C',TGC:'C',TGA:'*',TGG:'W',
CTT:'L',CTC:'L',CTA:'L',CTG:'L',CCT:'P',CCC:'P',CCA:'P',CCG:'P',CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',CGT:'R',CGC:'R',CGA:'R',CGG:'R',
ATT:'I',ATC:'I',ATA:'I',ATG:'M',ACT:'T',ACC:'T',ACA:'T',ACG:'T',AAT:'N',AAC:'N',AAA:'K',AAG:'K',AGT:'S',AGC:'S',AGA:'R',AGG:'R',
GTT:'V',GTC:'V',GTA:'V',GTG:'V',GCT:'A',GCC:'A',GCA:'A',GCG:'A',GAT:'D',GAC:'D',GAA:'E',GAG:'E',GGT:'G',GGC:'G',GGA:'G',GGG:'G'};
const AMINO_MASS={A:89.09,R:174.20,N:132.12,D:133.10,C:121.16,E:147.13,Q:146.15,G:75.07,H:155.16,I:131.17,L:131.17,K:146.19,M:149.21,F:165.19,P:115.13,S:105.09,T:119.12,W:204.23,Y:181.19,V:117.15};
const HYDRO={A:1.8,R:-4.5,N:-3.5,D:-3.5,C:2.5,Q:-3.5,E:-3.5,G:-0.4,H:-3.2,I:4.5,L:3.8,K:-3.9,M:1.9,F:2.8,P:-1.6,S:-0.8,T:-0.7,W:-0.9,Y:-1.3,V:4.2};
const STOP2=new Set(['TAA','TAG','AGA','AGG']);
const START2=new Set(['ATT','ATC','ATA','ATG','GTG']);
const STOP11=new Set(['TAA','TAG','TGA']);
const START11=new Set(['TTG','CTG','ATT','ATC','ATA','ATG','GTG','TTA']);
function parseFasta(text){const out=[];let header='Sequence_1',seq='';const lines=text.replace(/\r/g,'').split('\n');for(const raw of lines){const line=raw.trim();if(!line)continue;if(line.startsWith('>')){if(seq)out.push({header,seq});header=line.slice(1).trim()||`Sequence_${out.length+1}`;seq='';}else{for(const c of line.toUpperCase().replace(/U/g,'T'))if('ATGCRYSWKMBDHVN'.includes(c))seq+=c;}}if(seq)out.push({header,seq});return out;}
function revcomp(s){const m={A:'T',T:'A',G:'C',C:'G',R:'Y',Y:'R',S:'S',W:'W',K:'M',M:'K',B:'V',V:'B',D:'H',H:'D',N:'N'};return [...s].reverse().map(c=>m[c]||'N').join('');}
function translate(s,frame=0,code=1){let out='';const starts=code==2?START2:code==11?START11:new Set(['ATG']);for(let i=frame;i+2<s.length;i+=3){let c=s.slice(i,i+3),aa=CODONS[c]||'X';if(code==2){if(c==='ATA')aa='M';if(c==='TGA')aa='W';if(c==='AGA'||c==='AGG')aa='*';}if(code==11&&starts.has(c)&&i===frame)aa='M';out+=aa;}return out;}
function analyse(rec,code,minOrf){const s=rec.seq,L=s.length,A=(s.match(/A/g)||[]).length,T=(s.match(/T/g)||[]).length,G=(s.match(/G/g)||[]).length,C=(s.match(/C/g)||[]).length,amb=L-A-T-G-C,valid=A+T+G+C,gc=valid?100*(G+C)/valid:0,at=valid?100*(A+T)/valid:0;
 const skew=(x,y)=>x+y?(x-y)/(x+y):0;
 const codons={};for(let i=0;i+2<L;i+=3){let c=s.slice(i,i+3);codons[c]=(codons[c]||0)+1;}
 const rscu={};const groups={};for(const [c,a] of Object.entries(CODONS)){(groups[a]??=[]).push(c);}for(const [aa,cs] of Object.entries(groups)){let total=cs.reduce((n,c)=>n+(codons[c]||0),0);for(const c of cs)rscu[c]=total?((codons[c]||0)*cs.length/total):0;}
 const frames=[];for(let strand=0;strand<2;strand++){let seq=strand?revcomp(s):s;for(let f=0;f<3;f++)frames.push({frame:(strand?'-':'+')+(f+1),protein:translate(seq,f,code)});}
 const orfs=[];for(let strand=0;strand<2;strand++){let seq=strand?revcomp(s):s,starts=code==2?START2:code==11?START11:new Set(['ATG']),stops=code==2?STOP2:STOP11;for(let f=0;f<3;f++){let start=-1;for(let i=f;i+2<seq.length;i+=3){let c=seq.slice(i,i+3);if(start<0&&starts.has(c))start=i;if(start>=0&&stops.has(c)){let len=i+3-start;if(len>=minOrf){let a=strand?L-(i+3)+1:start+1,b=strand?L-start:i+3;orfs.push({strand:strand?'-':'+',frame:(strand?'-':'+')+(f+1),start:Math.min(a,b),end:Math.max(a,b),length:len,protein:translate(seq.slice(start,i),0,code)});}start=-1;}}}}
 const motifs=[['EcoRI','GAATTC'],['BamHI','GGATCC'],['HindIII','AAGCTT'],['HaeIII','GGCC'],['NotI','GCGGCCGC'],['PstI','CTGCAG'],['SmaI','CCCGGG']];const hits=[];for(const [name,m] of motifs){let p=s.indexOf(m);while(p>=0){hits.push({name,position:p+1,sequence:m});p=s.indexOf(m,p+1);}}
 const proteins=frames.map(x=>x.protein.replace(/\*/g,'')).filter(x=>x.length);const protein=proteins.sort((a,b)=>b.length-a.length)[0]||'';let mw=protein?protein.split('').reduce((n,a)=>n+(AMINO_MASS[a]||0),0)-18.015*(protein.length-1):0;let gravy=protein?protein.split('').reduce((n,a)=>n+(HYDRO[a]||0),0)/protein.length:0;
 let cpg=[];if(L>=200){for(let i=0;i+200<=L;i+=50){let w=s.slice(i,i+200),cg=(w.match(/CG/g)||[]).length,wg=(w.match(/[GC]/g)||[]).length/200,obs=(wg>0&&((w.match(/C/g)||[]).length)&&((w.match(/G/g)||[]).length))?cg*200/(((w.match(/C/g)||[]).length)*((w.match(/G/g)||[]).length)):0;if(wg>=.5&&obs>=.6)cpg.push({start:i+1,end:i+200,gc:(wg*100).toFixed(1),ratio:obs.toFixed(2)});}}
 return {header:rec.header,seq:s,length:L,A,T,G,C,amb,valid,gc,at,gcSkew:skew(G,C),atSkew:skew(A,T),tm: L<14?2*(A+T)+4*(G+C):64.9+41*(G+C-16.4)/Math.max(1,L),complement:[...s].map(c=>({A:'T',T:'A',G:'C',C:'G'}[c]||'N')).join(''),reverseComplement:revcomp(s),mrna:s.replace(/T/g,'U'),codons,rscu,frames,orfs,hits,cpg,protein,mw,gravy};}
function esc(x){return String(x).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));}
function stat(label,value){return `<div class="stat"><small>${label}</small><strong>${value}</strong></div>`;}
function card(title,body,wide=false){return `<article class="result-card ${wide?'wide':''}"><h3>${title}</h3>${body}</article>`;}
function table(headers,rows){return `<div style="overflow:auto"><table><thead><tr>${headers.map(x=>`<th>${x}</th>`).join('')}</tr></thead><tbody>${rows.map(r=>`<tr>${r.map(x=>`<td>${x}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;}
function render(a){const bars=[['A',a.A],['T',a.T],['G',a.G],['C',a.C],['Ambiguous',a.amb]],max=Math.max(1,...bars.map(x=>x[1]));let barHtml=bars.map(([n,v])=>`<div class="bar-row"><b>${n}</b><div class="bar"><i style="width:${100*v/max}%"></i></div><span>${v} (${a.length?(100*v/a.length).toFixed(1):0}%)</span></div>`).join('');
 const codonRows=Object.entries(a.codons).sort((x,y)=>y[1]-x[1]).slice(0,30).map(([c,n])=>[c,CODONS[c],n,a.rscu[c].toFixed(2)]);
 const frameRows=a.frames.map(f=>[f.frame, f.protein.length+' aa',`<span class="mono">${esc(f.protein.slice(0,240))}${f.protein.length>240?'…':''}</span>`]);
 const orfRows=a.orfs.map(o=>[o.strand,o.frame,o.start,o.end,o.length,esc(o.protein.slice(0,100))]);
 const hitRows=a.hits.map(h=>[h.name,h.position,h.sequence]);
 const cpgRows=a.cpg.map(x=>[x.start,x.end,x.gc+'%',x.ratio]);
 const proteinBox=a.protein?`<p>Longest translated frame used for approximate properties.</p>${table(['Property','Value'],[['Length',a.protein.length+' aa'],['Molecular weight',a.mw.toFixed(2)+' Da'],['GRAVY',a.gravy.toFixed(3)]])}<div class="mono">${esc(a.protein.slice(0,500))}</div>`:'<p class="muted">No translated protein residues available for property estimation.</p>';
 $('resultContent').innerHTML=`<div class="stats-grid">${stat('Sequence length',a.length.toLocaleString()+' bp')}${stat('GC content',a.gc.toFixed(2)+'%')}${stat('AT content',a.at.toFixed(2)+'%')}${stat('GC skew',a.gcSkew.toFixed(3))}${stat('Approx. Tm',a.tm.toFixed(1)+' °C')}${stat('ORFs detected',a.orfs.length)}</div><div class="result-grid">
 ${card('Nucleotide composition',barHtml)}
 ${card('Sequence summary',table(['Metric','Value'],[['A / T / G / C',`${a.A} / ${a.T} / ${a.G} / ${a.C}`],['Ambiguous bases',a.amb],['AT skew',a.atSkew.toFixed(3)],['Complete codons',Math.floor(a.length/3)],['GC valid-base denominator',a.valid]]))}
 ${card('Strand operations',`<b>Complement</b><div class="mono">${esc(a.complement)}</div><b>Reverse complement</b><div class="mono">${esc(a.reverseComplement)}</div><b>mRNA (5′→3′)</b><div class="mono">${esc(a.mrna)}</div>`,true)}
 ${card('Codon usage (top 30)',table(['Codon','AA','Count','RSCU'],codonRows))}
 ${card('Six-frame translation',table(['Frame','Length','Protein preview'],frameRows),true)}
 ${card('Open reading frames',a.orfs.length?table(['Strand','Frame','Start','End','Length','Protein preview'],orfRows):'<p class="muted">No ORFs meet the selected minimum length and start/stop criteria.</p>',true)}
 ${card('Restriction-site scan',a.hits.length?table(['Enzyme','Position (1-based)','Site'],hitRows):'<p class="muted">No listed restriction sites detected.</p>')}
 ${card('CpG island screen',a.cpg.length?table(['Start','End','GC','Obs/Exp'],cpgRows):'<p class="muted">No windows met this browser edition’s 200 bp, GC ≥50%, Obs/Exp ≥0.60 screening thresholds.</p>')}
 ${card('Protein properties',proteinBox)}
 </div>`;
}
function showError(msg){$('errorBox').textContent=msg;$('errorBox').hidden=false;}
function clearError(){$('errorBox').hidden=true;$('errorBox').textContent='';}
$('fastaFile').addEventListener('change',async e=>{const f=e.target.files[0];if(!f)return;$('sequenceInput').value=await f.text();$('fileStatus').textContent=`Loaded ${f.name} · ${f.size.toLocaleString()} bytes`;clearError();});
$('loadExample').addEventListener('click',()=>{$('sequenceInput').value='>Example_DNA_sequence\\nATGCGTACGTAGCTAGCTAGGCTAACCGTTAGCTAGCATGCTAGCTAGGCTAA';$('fileStatus').textContent='Example sequence loaded';clearError();});
$('analyseBtn').addEventListener('click',()=>{clearError();const parsed=parseFasta($('sequenceInput').value);if(!parsed.length){showError('No valid DNA sequence found. Paste a sequence or upload a FASTA file containing A, T, G, C or IUPAC nucleotide symbols.');return;}const code=Number($('geneticCode').value),min=Math.max(3,Number($('minOrf').value)||30);records=parsed;lastAnalyses=records.map(r=>analyse(r,code,min));activeIndex=0;$('results').hidden=false;$('resultMeta').textContent=`${records.length} sequence record(s) · genetic code ${code} · processed locally`;renderTabs();$('results').scrollIntoView({behavior:'smooth',block:'start'});});
function renderTabs(){$('recordTabs').innerHTML=records.map((r,i)=>`<button class="${i===activeIndex?'active':''}" data-i="${i}">${esc(r.header.slice(0,30))} (${r.seq.length} bp)</button>`).join('');$('recordTabs').querySelectorAll('button').forEach(b=>b.addEventListener('click',()=>{activeIndex=Number(b.dataset.i);renderTabs();render(lastAnalyses[activeIndex]);}));render(lastAnalyses[activeIndex]);}
function download(name,content,type){const blob=new Blob([content],{type}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;a.click();URL.revokeObjectURL(url);}
$('downloadCsv').addEventListener('click',()=>{if(!lastAnalyses.length)return;let rows=[['Sequence','Length_bp','A','T','G','C','Ambiguous','GC_percent','AT_percent','GC_skew','AT_skew','ORF_count']];lastAnalyses.forEach(a=>rows.push([a.header,a.length,a.A,a.T,a.G,a.C,a.amb,a.gc.toFixed(3),a.at.toFixed(3),a.gcSkew.toFixed(4),a.atSkew.toFixed(4),a.orfs.length]));download('fasta-analysis-summary.csv',rows.map(r=>r.map(v=>'"'+String(v).replace(/"/g,'""')+'"').join(',')).join('\n'),'text/csv');});
$('downloadReport').addEventListener('click',()=>{if(!lastAnalyses.length)return;const blocks=lastAnalyses.map(a=>`<h2>${esc(a.header)}</h2><p>Length: ${a.length} bp · GC: ${a.gc.toFixed(2)}% · AT: ${a.at.toFixed(2)}% · ORFs: ${a.orfs.length}</p><h3>Six-frame translation</h3><pre>${esc(a.frames.map(f=>f.frame+': '+f.protein).join('\n'))}</pre><h3>ORFs</h3><pre>${esc(JSON.stringify(a.orfs,null,2))}</pre><h3>Restriction sites</h3><pre>${esc(JSON.stringify(a.hits,null,2))}</pre>`).join('');download('fasta-analysis-report.html',`<!doctype html><html><head><meta charset="utf-8"><title>FASTA Analysis Report</title><style>body{font:15px Arial;max-width:1000px;margin:40px auto;padding:0 20px;color:#172536}pre{white-space:pre-wrap;background:#eef3f7;padding:12px}h1,h2{color:#087f78}</style></head><body><h1>FASTA Sequence Analysis Report</h1><p>Generated in browser. Values are computational estimates.</p>${blocks}</body></html>`,'text/html');});
