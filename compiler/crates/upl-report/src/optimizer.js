
{
const {cross_hybridization:cross,homogeneity:hom,isoform_coverage:iso}=data.optimizer;
const panel=el('optimization');
panel.classList.add('panel');
panel.innerHTML='<h2>Probe Set Optimization</h2>';
const add=(title,body,control='')=>panel.insertAdjacentHTML('beforeend',
  `<article><div class="head"><h3>${title}</h3>${control}</div>${body}</article>`);
const metrics=items=>'<div class="opt-metrics">'+items.map(([name,value,note=''])=>
  `<div><div class="muted">${name}</div><span class="count">${value}</span> <span class="muted">${note}</span></div>`).join('')+'</div>';
const details=(title,body)=>`<details><summary>${title}</summary>${body}</details>`;
const scroll=content=>`<div class="scroll">${content}</div>`;
const precise=n=>Number.isFinite(n)&&n!==0&&Math.abs(n)<0.01?n.toPrecision(3):num(n);
if(cross){
  const r=cross.rows, params=cross.parameters;
  const targets=Object.entries(r.per_target_counts||{}).map(([target,v])=>({target,input_units:num(v.input_units),retained_units:num(v.output_units)}));
  const labels={perc_identity:'Minimum identity (%)',min_alignment_length:'Minimum length (bp)',coverage:'Alignment coverage (%)'};
  const settings=Object.entries(params).map(([key,value])=>{
    if(key==='allowed_interactions'&&Array.isArray(value))value=value.map(rule=>rule.parts.join(' ↔ ')+' ('+rule.scope+')').join('; ')||'None';
    if(Array.isArray(value))value=value.join(', ');
    return `<span>${esc(labels[key]||label(key))}: ${esc(value)}</span>`;
  }).join('');
  add('Cross-hybridization',metrics([['Conflicts before',num(r.conflicts_before)],['Conflicts after',num(r.conflicts_after)],['Units removed',num(r.removed_units)]])+
    details('Parameters and target counts',
      '<div class="muted">Counts refer to functional probe units. Zero predicted sequence conflicts does not rule out hybridization.</div>'+
      `<div class="opt-legend"><span>Exempted hits: ${num(r.allowed_interaction_count)}</span>${settings}</div>`+
      (targets.length?scroll(table(['target','input_units','retained_units'],targets)):'')));
}
if(hom){
  const props=hom.properties, rows=Object.entries(hom.rows);
  const property=p=>esc(p.name)+(p.unit?' ('+esc(p.unit)+')':'');
  const selector=props.length>1?'<select id="opt-property" aria-label="Optimization property">'+props.map(p=>'<option>'+property(p)+'</option>').join('')+'</select>':props.length?property(props[0]):'';
  const totals=[['Requested units',num(hom.requested)],['Selected units',num(hom.selected)]];
  if(hom.shortfall>0)totals.push(['Shortfall',`<span class="warning">${num(hom.shortfall)}</span>`]);
  add('Property Homogeneity',metrics(totals)+'<div id="opt-ranges"></div>'+details('Selection statistics','<div id="opt-stats"></div>'),selector);
  function showProperty(){
    const p=props[el('opt-property')?.selectedIndex??0];
    const samples=rows.map(([target,r])=>({target,r,s:r.attribute_statistics?.[p?.name]||{},before:r.input_attribute_statistics?.[p?.name]?.std}));
    const compare=samples.some(v=>Number.isFinite(v.before));
    let low=Infinity,high=-Infinity;
    for(const {s} of samples)if(Number.isFinite(s.min)&&Number.isFinite(s.max)){low=Math.min(low,s.min);high=Math.max(high,s.max)}
    const pos=n=>high===low?50:100*(n-low)/(high-low);
    const range=s=>Number.isFinite(s.min)&&Number.isFinite(s.max)?precise(s.min)+' – '+precise(s.max):'—';
    const bands=samples.map(({target,s,before})=>{
      const band=Number.isFinite(s.min)&&Number.isFinite(s.max)?
        `<div class="opt-range"><i style="left:${pos(s.min)}%;width:${pos(s.max)-pos(s.min)}%"></i>`+
        (Number.isFinite(s.mean)?`<b title="Mean: ${precise(s.mean)}" style="left:${pos(s.mean)}%"></b>`:'')+'</div>':'';
      return `<tr><td>${esc(target)}</td><td>${range(s)}</td><td style="width:42%">${band}</td><td>${compare?precise(before)+' → ':''}${precise(s.std)}</td></tr>`;
    }).join('');
    el('opt-ranges').innerHTML=bands?scroll(`<table><thead><tr><th>Target</th><th>Selected range</th><th title="Selected minimum, mean and maximum">Min · Mean · Max</th><th title="Population standard deviation at the homogeneity step">SD · ${compare?'Input → Selected':'Selected'}</th></tr></thead><tbody>${bands}</tbody></table>`):'<span class="muted">No target statistics</span>';
    const stats=samples.map(({target,r,s})=>({target,requested_units:num(r.requested_units),selected_units:num(r.output_units),
      shortfall:num(r.shortfall),mean:precise(s.mean),standard_deviation:precise(s.std),'min / max':range(s)}));
    el('opt-stats').innerHTML=(p?`<div class="muted">${property(p)} · Weight ${precise(p.weight)}</div>`:'')+
      (stats.length?scroll(table(Object.keys(stats[0]),stats)):'');
  }
  if(el('opt-property'))el('opt-property').onchange=showProperty;
  showProperty();
}
if(iso){
  const {total,covered,effective,threshold,unevaluated}=iso,rows=Object.entries(iso.rows);
  const status=r=>r.status==='not_applicable'?'Not applicable':'Insufficient data';
  const percent=n=>Number.isFinite(n)?precise(n*100)+'%':'—';
  const rate=(title,n)=>[title,percent(n==null?null:n/total),n==null?'':'· '+num(n)+'/'+num(total)];
  let body=total?metrics([rate('Isoform coverage',covered),rate('Effective coverage',effective)]):
    (rows.length&&rows.every(([,r])=>r.status==='not_applicable')?'Not applicable':'Insufficient data');
  if(total&&covered!=null&&effective!=null){
    const parts=[[effective,'var(--accent)','≥'+num(threshold)+(threshold===1?' probe':' probes')]];
    if(threshold>1)parts.push([covered-effective,'#83b4ad',threshold===2?'1 probe':'1–'+num(threshold-1)+' probes']);
    parts.push([total-covered,'#e4eaf0','Uncovered']);
    body+='<div class="opt-stack">'+parts.map(([n,color,title])=>`<i title="${title}: ${num(n)}" style="width:${100*n/total}%;background:${color}"></i>`).join('')+'</div>'+
      '<div class="opt-legend muted">'+parts.map(([n,color,title])=>`<span><i style="background:${color}"></i>${title} · ${num(n)}</span>`).join('')+'</div>';
  }
  if(unevaluated)body+='<div class="muted">Unevaluated targets: '+num(unevaluated)+'</div>';
  const targets=rows.map(([target,r])=>{
    const ok=r.status==='ok'&&r.total_isoforms>0;
    return {target,total_isoforms:ok?num(r.total_isoforms):'—',covered_isoforms:ok?num(r.covered_isoforms):'—',
      isoform_coverage:ok?percent(r.isoform_coverage):status(r),effective_coverage:ok?percent(r.effective_isoform_coverage):'—',
      'probes per transcript':ok?Object.entries(r.isoform_probe_counts||{}).map(([id,n])=>id+': '+num(n)).join(' · ')||'—':r.reason};
  });
  add('Isoform Coverage',body+(targets.length?details('Targets and transcripts','<div id="opt-transcripts">'+scroll(table(Object.keys(targets[0]),targets))+'</div>'):''));
}
}
