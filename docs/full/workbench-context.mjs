/** Official public HPA/UniProt snapshot. No personal abundance inferred. */
export const CONTEXT_URL = 'data/workbench-context.json';
const escape = s => String(s ?? '').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(n,unit)=> n==null?'not reported':unit==='MS intensity'?Number(n).toLocaleString('en-US',{maximumFractionDigits:1}):Number(n).toFixed(1);
const link=(url,label,cls='')=>`<a ${cls?'class="'+cls+'"':''} href="${escape(url)}" target="_blank" rel="noopener noreferrer">${escape(label)}</a>`;
const sanitizeColor=s=>/^#[0-9a-f]{6}$/i.test(s)?s:'#68b3cb';
const groupName=t=>({'Binding site':'Binding','Region':'Stability region','Natural variant':'Natural variants','Mutagenesis':'Mutagenesis','Modified residue':'PTM','Cross-link':'PTM','Alternative sequence':'Isoforms'}[t]||t);
export function getVisibleRows(dataset,{search='',sort='abundance',limit=10}={}){
 const q=search.toLowerCase().trim();
 const rows=dataset.rows.filter(r=>!q||r.label.toLowerCase().includes(q)||(r.group||'').toLowerCase().includes(q));
 if(sort==='abundance')rows.sort((a,b)=>(b.value??-1)-(a.value??-1)||a.label.localeCompare(b.label));
 if(sort==='alphabetical')rows.sort((a,b)=>a.label.localeCompare(b.label));
 return {rows:rows.slice(0,limit===0?rows.length:limit),total:rows.length,allMax:Math.max(0,...dataset.rows.map(r=>r.value??0))};
}
const featureColor=t=>({'Binding site':'#4bd5d9','Region':'#f1bd7a','Natural variant':'#f087a8','Mutagenesis':'#a7a7fa','Modified residue':'#8fd4b6','Cross-link':'#8fd4b6','Alternative sequence':'#9caec1'}[t]||'#9caec1');
const evidenceName = code=>({'ECO:0000269':'Experimental evidence','ECO:0007744':'High-throughput direct evidence','ECO:0000303':'Author statement','ECO:0000305':'Curator inference'}[code]||code);
const evidenceLink=e=>e.source==='PubMed'&&/^\d+$/.test(e.id)?link('https://pubmed.ncbi.nlm.nih.gov/'+e.id+'/',e.id):e.source==='PDB'?link('https://www.rcsb.org/structure/'+e.id,e.id):escape(e.id||'');
export function makeBiologicalContext(container,{onSelectResidue=()=>{},openPage=()=>{}}={}){
 let data,root,ready,mode='tissue',sort='abundance',limit=10,search='',featureFilter='all',lastKey=null;
 const q=s=>root.querySelector(s);
 function renderChart(){
  const d=data.datasets[mode],v=getVisibleRows(d,{search,sort,limit});
  q('[data-wbc-plotname]').textContent=d.label;
  q('[data-wbc-unit]').textContent=d.unit;
  q('[data-wbc-bars]').innerHTML=v.rows.length?v.rows.map((r,i)=>{
   const frac=r.value==null?0:v.allMax>0?r.value/v.allMax:0;
   return `<li class="wbc-row" title="${escape((r.group||'')+' · '+fmt(r.value,d.unit)+' '+d.unit)}">
    <div class="wbc-rank">${i+1}</div>
    <div class="wbc-rlabel">${r.url?link(r.url,r.label):escape(r.label)}${r.group&&r.group!==r.label?`<span>${escape(r.group)}</span>`:''}</div>
    <div class="wbc-track" aria-label="${escape(r.label+' '+fmt(r.value,d.unit)+' '+d.unit)}"><div class="wbc-bar" style="width:${Math.max(0,Math.min(100,frac*100))}%;background:${sanitizeColor(r.color)}"></div></div>
    <span class="wbc-num">${fmt(r.value,d.unit)}</span></li>`;
  }).join(''):'<li class="wbc-no">No matching rows. Try a different search term.</li>';
  q('[data-wbc-chart-note]').innerHTML=`<b>${v.rows.length}/${v.total}</b> matching rows · ${escape(d.note)} <span class="wbc-muted">Linear scale anchored to entire selected dataset (max ${fmt(v.allMax,d.unit)} ${escape(d.unit)}).</span> ${link(d.url,'Official chart')}`;
 }
 function renderFeatures(){
  const filtered=data.features.filter(f=>featureFilter==='all'||groupName(f.type)===featureFilter);
  q('[data-wbc-features]').innerHTML=filtered.map((f,i)=>{
   const pos=f.start===f.end?f.start:f.start+'–'+f.end;
   const target=f.canonicalFocus.length;
   const eid='feat-'+data.features.indexOf(f);
   return `<article class="wbc-feature" style="--accent:${featureColor(f.type)}">
    <div class="wbc-feature-top"><div><span class="wbc-feature-type">${escape(groupName(f.type))}</span><h4>${escape(f.label)}</h4></div><span class="wbc-pos">${pos}</span></div>
    <p>${escape(f.note)}</p>
    <div class="wbc-feature-controls">
    ${target?`<label class="wbc-sr" for="${eid}">Mapped residue</label><select id="${eid}" aria-label="Canonical position to focus">${f.canonicalFocus.map(k=>{const n=+k.slice(2);return `<option value="${k}">A:${n} · ${escape(data.uniprotSequence[n-1])}</option>`;}).join('')}</select><button type="button" data-wbc-focus="${eid}">Focus 3D</button>`:'<span class="wbc-muted">No coordinate mapping in archived chain A.</span>'}</div>
    <div class="wbc-evidence">${f.evidence.length?[...new Set(f.evidence.map(e=>evidenceName(e.code)))].map(escape).join(' / ') + ' · '+f.evidence.map(evidenceLink).filter(Boolean).join(', '):'No feature-level evidence citation in the returned entry.'}</div>
   </article>`;
  }).join('');
  const selected=q('[data-wbc-feature-count]'); selected.textContent=filtered.length+' public features';
 }
 function render(){
  const s=data.hpaSummary;
  root.innerHTML=`
  <div class="wbc-head"><div><div class="wbc-kicker">PUBLIC PROTEIN ATLAS</div><h3>Biology beyond the structure</h3>
  <p>Human reference expression, curated residues and deposited models. These are not measurements in your cells.</p></div>
  <span class="wbc-tag">HPA v${escape(data.hpaRelease)} · Swiss-Prot</span></div>
  <div class="wbc-ident"><b>NQO1</b><span>UniProt ${link(data.sources.uniprot,'P15559')} · ENSG00000181019 · EC 1.6.5.2</span>
  <div class="wbc-pill-group"><span>${data.uniprotLength} aa / protomer</span><span>${(data.uniprotMassDa/1000).toFixed(2)} kDa / protomer</span><span>Homodimer · FAD cofactor</span><span>Cytosolic localization</span></div></div>
  <div class="wbc-kpis">
   <div><small>Bulk RNA tissue</small><b>493.1 <em>nTPM</em></b><span>Stomach · consensus</span></div>
   <div><small>Single-cell type group</small><b>1,080.9 <em>nCPM</em></b><span>Barrier epithelial cells</span></div>
   <div><small>Brain nuclei</small><b>34.7 <em>nCPM</em></b><span>Choroid plexus epithelial cells</span></div>
  </div>
  <div class="wbc-body-grid">
   <section class="wbc-card">
    <div class="wbc-section-heading"><div><div class="wbc-kicker">REFERENCE EXPRESSION</div><h4 data-wbc-plotname></h4></div><b class="wbc-unit" data-wbc-unit></b></div>
    <div class="wbc-controls">
    <label>Dataset<select data-wbc-mode>${Object.entries(data.datasets).map(([k,x])=>`<option value="${k}">${escape(x.label)}</option>`).join('')}</select></label>
    <label>Order<select data-wbc-sort><option value="abundance">Highest abundance</option><option value="source">Source order</option><option value="alphabetical">A–Z</option></select></label>
    <label>Search<input data-wbc-search type="search" placeholder="e.g. cortex, kidney, glia"></label>
    <label>Show<select data-wbc-limit><option value="10">Top 10</option><option value="20">Top 20</option><option value="0">All available</option></select></label>
    </div>
    <ol class="wbc-bars" data-wbc-bars></ol><p class="wbc-caption" data-wbc-chart-note></p>
    <details class="wbc-detail"><summary>What are nTPM, nCPM, and intensity?</summary><p>nTPM is normalized transcripts-per-million for bulk RNA; nCPM is normalized counts-per-million in HPA single-cell/nucleus summaries. MS intensity is a relative protein-abundance readout specific to its dataset. They do not share a conversion factor and should not be numerically compared across assays. No genotype-specific expression, catalytic activity or personal tissue level is inferred here.</p></details>
   </section>
   <section class="wbc-card wbc-context-card">
    <div class="wbc-kicker">OBSERVED CELLULAR CONTEXT</div><h4>Cytosol & tissue pattern</h4>
    <div class="wbc-location"><div class="wbc-cell" role="img" aria-label="Schematic cell with highlighted cytosol, not an experimental microscopy image"><i class="wbc-nucleus"></i><i class="wbc-dot wbc-d1"></i><i class="wbc-dot wbc-d2"></i><i class="wbc-dot wbc-d3"></i><i class="wbc-dot wbc-d4"></i><i class="wbc-dot wbc-d5"></i><i class="wbc-dot wbc-d6"></i></div><div><b>Cytosol</b><span>HPA immunofluorescence · enhanced reliability</span><small>Schematic location, not microscopy</small></div></div>
    <div class="wbc-table"><div class="wbc-th"><span>HPA IF cell line</span><span>RNA nTPM</span><span>Observed</span></div>${data.localization.map(l=>`<div><span>${escape(l.line)}</span><b>${l.expression.toFixed(1)}</b><span>${escape(l.location)}</span></div>`).join('')}</div>
    <p class="wbc-caption">Antibody HPA007308 · ${link(data.sources.subcellular,'Microscopy and validation')}</p>
    <dl class="wbc-dl"><dt>Bulk tissue RNA</dt><dd>${escape(s['RNA tissue specificity'])}, ${escape(s['RNA tissue distribution'])}</dd><dt>Single-cell RNA</dt><dd>${escape(s['RNA single cell type specificity'])}, ${escape(s['RNA single cell type distribution'])}</dd><dt>Brain region RNA</dt><dd>${escape(s['RNA brain regional specificity'])}, ${escape(s['RNA brain regional distribution'])}</dd><dt>Protein evidence</dt><dd>${escape(s['Evidence'])}; IHC ${escape(s['Reliability (IH)'])}</dd></dl>
    <h5>Additional HPA tissue–cell enrichment annotations</h5><ul class="wbc-list">${s['RNA tissue cell type enrichment'].map(x=>`<li>${escape(x)}</li>`).join('')}</ul>
    <details class="wbc-detail"><summary>Protein MS enrichment (other assay)</summary><p>HPA reports group-enriched intensity in distal tubules, glomeruli and large ducts. These are population-reference protein data, not enzyme activity.</p><div class="wbc-table">${Object.entries(s['Protein cell type specific Intensity']||{}).map(([k,v])=>`<div><span>${escape(k)}</span><b>${Number(v).toLocaleString('en-US')}</b></div>`).join('')}</div></details>
    <h5>Curated reaction links</h5><div class="wbc-reactions">${data.reactionLinks.map(r=>link('https://www.rhea-db.org/rhea/'+r.id,r.label)).join('')}</div>
    <p class="wbc-caption">NAD(P)H → FAD → quinone reduction. These are curated reaction identities, not binding or turnover predictions for any candidate.</p>
   </section>
  </div>
  <section class="wbc-card wbc-feature-panel">
   <div class="wbc-section-heading"><div><div class="wbc-kicker">CANONICAL PROTEIN FEATURES</div><h4>UniProt annotation → exact residue</h4></div><span class="wbc-tag">P15559 v${escape(data.uniprotEntryVersion)}</span></div>
   <div class="wbc-feature-toolbar"><label>Feature class<select data-wbc-featurefilter><option value="all">All classes</option>${[...new Set(data.features.map(f=>groupName(f.type)))].map(k=>`<option>${escape(k)}</option>`).join('')}</select></label><span data-wbc-feature-count></span><span class="wbc-focus-status" aria-live="polite"></span></div>
   <div class="wbc-feature-map" data-wbc-feature-map aria-label="Canonical UniProt feature distribution across 274 amino acids"></div>
   <div class="wbc-feature-grid" data-wbc-features></div>
   <p class="wbc-caption">Canonical numbering is retained. Exact chain A mapping: 270 resolved archive residues; the expected P187S substitution is the only sequence difference from the reference in these mapped residues. Features describe public evidence, not observed occupancy in the personal archive. The active structure may omit additional positions. ${link(data.sources.uniprot,'UniProt P15559')}.</p>
  </section>
  <details class="wbc-card wbc-structures">
    <summary><strong>Public structural catalog</strong> · ${data.pdb.length} PDB cross-references</summary>
    <p class="wbc-caption">Cross-references from the reviewed UniProt record. Resolution and chain coverage are experimental metadata; deposited asymmetric-unit chain count is not the biological oligomer count.</p>
    <div class="wbc-pdb-grid">${data.pdb.map(p=>`<a href="https://www.rcsb.org/structure/${escape(p.id)}" target="_blank" rel="noopener noreferrer"><b>${escape(p.id)}</b><span>${escape(p.method)} · ${escape(p.resolution).replace(/ A$/,' Å')}</span><small>${escape(p.chains)}</small></a>`).join('')}</div>
    <div class="wbc-links">${link(data.sources.structure,'HPA structure browser')} ${link('https://alphafold.ebi.ac.uk/entry/P15559','AlphaFold DB reference (predicted)')} ${link(data.sources.uniprot,'UniProt entry')}</div>
  </details>
  <details class="wbc-card wbc-provenance"><summary>Source and release ledger</summary>
  <p>Human Protein Atlas release ${escape(data.hpaRelease)}; retrieved ${escape(data.sourceDate)}. Swiss-Prot entry version ${data.uniprotEntryVersion}, annotation date ${escape(data.uniprotLastAnnotation)}. Charts are direct official plotted data; the app has no live external API dependency.</p>
  <div class="wbc-links">${link(data.sources.hpa,'HPA summary')} ${link(data.sources.tissue,'Tissue')} ${link(data.sources.singleCell,'Single cell')} ${link(data.sources.brain,'Brain')} ${link(data.sources.subcellular,'Subcellular')} ${link(data.sources.hpaJSON,'HPA JSON')} ${link(data.sources.uniprotJSON,'UniProt JSON')}</div>
  <p class="wbc-muted">Source hashes and chart identifiers are retained in the bundled JSON for reproduction. Credit: Human Protein Atlas and UniProt Consortium; display/formatting adapted for this workbench. ${link("https://www.proteinatlas.org/about/licence","HPA terms (CC BY 4.0)")}; ${link("https://www.uniprot.org/api-documentation/","UniProt terms (CC BY 4.0)")}. Integrated datasets may carry additional source-specific terms.</p></details>`;
  q('[data-wbc-mode]').value=mode;
  q('[data-wbc-sort]').value=sort;
  q('[data-wbc-limit]').value=limit;
  q('[data-wbc-search]').value=search;
  q('[data-wbc-featurefilter]').value=featureFilter;
  q('[data-wbc-feature-map]').innerHTML=`<div class="wbc-seqaxis"><span style="left:0">1</span><span style="left:${100*79/273}%">80</span><span style="left:${100*186/273}%">187</span><span style="left:100%">274</span></div>${['Binding','Stability region','Natural variants','Mutagenesis','PTM','Isoforms'].map(g=>`<div class="wbc-seqline"><span>${g}</span><div class="wbc-seqtrack">${data.features.filter(f=>groupName(f.type)===g).map(f=>`<button type="button" data-wbc-mapkey="${escape(f.canonicalFocus[0]||'')}" style="left:${100*(f.start-1)/274}%;width:${Math.max(0.8,100*(f.end-f.start+1)/274)}%;background:${featureColor(f.type)}" title="${escape(f.label+' '+f.start+'–'+f.end)}" aria-label="Focus ${escape(f.label+' '+f.start+'–'+f.end)}"></button>`).join('')}</div></div>`).join('')}`;
  renderChart();renderFeatures();
 }
 function focus(key){
  if(!key||!/^A:\d+$/.test(key))return;
  lastKey=key;
  q('.wbc-focus-status').textContent='Focused '+key+' · '+data.uniprotSequence[+key.slice(2)-1];
  onSelectResidue(key);
 }
 async function init(){
  if(!ready)ready=fetch(CONTEXT_URL).then(r=>{if(!r.ok)throw Error('Public context snapshot unavailable ('+r.status+')');return r.json();}).then(d=>{
   data=d;root=document.createElement('div');root.className='wbctx';container.replaceChildren(root);render();
   root.addEventListener('change',e=>{
    const t=e.target;
    if(t.matches('[data-wbc-mode]')){mode=t.value;renderChart();}
    if(t.matches('[data-wbc-sort]')){sort=t.value;renderChart();}
    if(t.matches('[data-wbc-limit]')){limit=+t.value;renderChart();}
    if(t.matches('[data-wbc-featurefilter]')){featureFilter=t.value;renderFeatures();}
   });
   root.addEventListener('input',e=>{if(e.target.matches('[data-wbc-search]')){search=e.target.value;renderChart();}});
   root.addEventListener('click',e=>{
    const f=e.target.closest('[data-wbc-focus]'),m=e.target.closest('[data-wbc-mapkey]');
    if(f){const sel=q('#'+f.dataset.wbcFocus);if(sel)focus(sel.value);}
    if(m)focus(m.dataset.wbcMapkey);
   });
   return d;
  }).catch(err=>{container.textContent='Public biological context could not load: '+err.message;throw err;});
  return ready;
 }
 function select(key){lastKey=key;if(root&&key)q('.wbc-focus-status').textContent='Selected '+key;}
 function stop(){}
 return {init,stop,select,get selected(){return lastKey;}};
}
