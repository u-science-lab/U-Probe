"""Self-contained, protocol-driven English HTML design reports."""
import json
import base64
from datetime import datetime
from pathlib import Path

import pandas as pd

from uprobe.core.process import filter_table
from uprobe.core.process.sequence_filter import sequence_filter_description
from .formatting import prepare_result_table
from .excel import column_styles, exceeds_excel_rows, workbook_bytes
from ..hybridization import declares_hybridization, describe_conditions

# Raw candidates embedded as rows: the raw dialog previews this many. The whole raw table is the
# run's raw TSV/XLSX (--raw), or a workbook embedded with summary.report.embed_raw: true.
RAW_PREVIEW_ROWS = 100


def _optimizer_data(df, protocol):
    """Summarize only recorded stages, keeping their per-target evidence intact."""
    reports = df.attrs.get("optimizer") or {}
    post = protocol.get("post_process") or {}
    result = {}

    cross = reports.get("cross_hybridization")
    if isinstance(cross, dict):
        config = post.get("cross_hybridization") or {}
        parameters = {}
        if config:
            # Resolve omitted options with the same defaults as the executed stage.
            from ..process.cross_hybridization import _settings
            try:
                _, oligos, _, _, identity, coverage, length, strategy = _settings(config, protocol)
                parameters = dict(aligner="blastn", perc_identity=identity, coverage=coverage,
                                  min_alignment_length=length, strategy=strategy, oligos=oligos,
                                  allowed_interactions=config.get("allowed_interactions", []))
            except ValueError:
                parameters = {k: v for k, v in config.items() if k != "enabled"}
        result["cross_hybridization"] = dict(rows=cross, parameters=parameters)

    hom = reports.get("homogeneity")
    if isinstance(hom, dict):
        def total(key):
            values = [row.get(key) for row in hom.values()]
            return sum(values) if values and None not in values else None

        units = {"annealing_temperature": "°C", "tm": "°C", "length": "nt",
                 "fold_score": "kcal/mol", "rna_dna_dg37": "kcal/mol",
                 "gc_content": "fraction", "base_fraction": "fraction", "max_homopolymer": "nt"}
        by_name = {"tm_diff": "°C"}
        for name, attr in (protocol.get("attributes") or {}).items():
            kind = str(attr.get("type", "")).lower()
            if kind == "difference":
                sources = {by_name.get(key, "") for key in attr.get("of", [])}
                by_name[name] = sources.pop() if len(sources) == 1 else ""
            else:
                by_name[name] = units.get(kind, attr.get("unit", ""))
        first = next(iter(hom.values()), {})
        weights = first.get("weights") or (post.get("homogeneity") or {}).get("properties") or {}
        names = first.get("properties") or weights or first.get("attribute_statistics") or {}
        properties = [dict(name=name, unit=by_name.get(name, ""), weight=weights.get(name)) for name in names]
        result["homogeneity"] = dict(rows=hom, requested=total("requested_units"), selected=total("output_units"),
                                     shortfall=total("shortfall"), properties=properties)

    iso = reports.get("isoform_coverage")
    if isinstance(iso, dict):
        threshold = (post.get("isoform_coverage") or {}).get("min_probes_per_isoform", 1)
        evaluated = [r for r in iso.values() if r.get("status") == "ok" and (r.get("total_isoforms") or 0) > 0]

        def covered_count(row, effective):
            if not effective and row.get("covered_isoforms") is not None:
                return row["covered_isoforms"]
            counts = row.get("isoform_probe_counts") or {}
            if len(counts) == row["total_isoforms"]:
                return sum(n >= (threshold if effective else 1) for n in counts.values())
            fraction = row.get("effective_isoform_coverage" if effective else "isoform_coverage")
            return round(fraction * row["total_isoforms"]) if fraction is not None else None

        def aggregate(effective):
            counts = [covered_count(row, effective) for row in evaluated]
            return sum(counts) if None not in counts else None

        result["isoform_coverage"] = dict(rows=iso, threshold=threshold, total=sum(r["total_isoforms"] for r in evaluated),
                                          covered=aggregate(False), effective=aggregate(True),
                                          unevaluated=len(iso) - len(evaluated))
    return result


def build_report_data(df, protocol, raw_df=None, csv_filename=None):
    display_df = prepare_result_table(df, protocol)
    display_raw = prepare_result_table(raw_df.head(RAW_PREVIEW_ROWS), protocol) if raw_df is not None else None
    target_col = next((c for c in ("target", "gene") if c in df.columns), None)
    raw_target = next((c for c in ("target", "gene") if raw_df is not None and c in raw_df.columns), None)
    requested = []
    for target in protocol.get("targets", []):
        requested.extend(str(k) for k in target) if isinstance(target, dict) else requested.append(str(target))
    if not requested and target_col:
        requested = df[target_col].dropna().astype(str).unique().tolist()
    requested = list(dict.fromkeys(requested))
    counts = df[target_col].astype(str).value_counts().to_dict() if target_col else {}
    raw_counts = raw_df[raw_target].astype(str).value_counts().to_dict() if raw_target else {}
    filters = protocol.get("post_process", {}).get("filters", {}) or {}
    def passing(conditions):
        # A report never fails on its diagnostics: a table without a filter's column gives no count.
        if raw_df is None:
            return None
        try:
            return filter_table(raw_df.copy(), conditions)
        except ValueError:
            return None

    filtered = passing(filters)
    diagnostics = []
    for key, config in filters.items():
        if not isinstance(config, dict) or ("condition" not in config and config.get("type") != "sequence_pattern"):
            continue
        passed = passing({key: config})
        passed = len(passed) if passed is not None else None
        condition = sequence_filter_description(config) if config.get("type") == "sequence_pattern" else config["condition"]
        diagnostics.append({"metric": key, "condition": condition, "passed": passed,
                            "rejected": len(raw_df) - passed if passed is not None else None})
    summary = protocol.get("summary", {}) or {}
    settings = summary.get("report", {}) or {}
    attributes = protocol.get("attributes", {}) or {}
    configured = summary.get("attributes", []) or []
    numeric = [c for c in (list(configured) or list(attributes)) if c in df and pd.api.types.is_numeric_dtype(df[c])]
    if not numeric:
        numeric = [c for c in df.select_dtypes(include="number").columns if c not in {"start", "end", "n_trans"}]
    metrics = [c for c in settings.get("key_metrics", numeric[:3]) if c in df][:3]
    table_columns = list(display_df.columns)
    statistics = []
    for col in numeric:
        values = pd.to_numeric(df[col], errors="coerce").dropna()
        values = values[values.map(lambda x: float("-inf") < x < float("inf"))]
        if values.empty:
            continue
        unit = "°C" if attributes.get(col, {}).get("type") in {"annealing_temperature", "tm"} else ""
        histogram = pd.cut(values, bins=12, include_lowest=True).value_counts(sort=False)
        statistics.append({"name": col, "median": float(values.median()), "min": float(values.min()),
                           "max": float(values.max()), "unit": unit,
                           "bins": [{"label": str(interval), "count": int(count)} for interval, count in histogram.items()]})
    covered = sum(counts.get(t, 0) > 0 for t in requested) if target_col else None
    state = "empty" if df.empty else "partial" if covered is not None and covered < len(requested) else "complete"
    optimizer = _optimizer_data(df, protocol)
    return {
        **({"optimizer": optimizer} if optimizer else {}),
        "name": str(protocol.get("name", "Probe design")), "genome": str(protocol.get("genome", "Not specified")),
        "source": str(protocol.get("extracts", {}).get("target_region", {}).get("source", "Not specified")),
        "generated": datetime.now().strftime("%Y-%m-%d %H:%M"), "state": state,
        "finalCount": len(df), "rawCount": len(raw_df) if raw_df is not None else None,
        "filterCount": len(filtered) if filtered is not None and filters else None,
        "filtersConfigured": bool(filters), "covered": covered, "targetCount": len(requested),
        "targets": [{"target": t, "raw": raw_counts.get(t, 0) if raw_target else None,
                     "final": counts.get(t, 0) if target_col else None} for t in requested],
        "diagnostics": diagnostics, "postProcessStages": df.attrs.get('post_process_stages', []), "metrics": metrics, "statistics": statistics,
        "columns": list(display_df.columns), "tableColumns": table_columns,
        "columnStyles": column_styles(display_df.columns, protocol),
        "sequenceColumns": [c for c in ["target_region"] + list(protocol.get("probes", {})) if c in display_df],
        "rows": json.loads(display_df.to_json(orient="records")),
        "rawColumns": list(display_raw.columns) if display_raw is not None else [],
        "rawRows": json.loads(display_raw.to_json(orient="records")) if display_raw is not None else [],
        "csvFilename": Path(csv_filename or "probes.csv").name,
        "hybridization": describe_conditions(protocol) if declares_hybridization(protocol) else [],
        "protocol": protocol,
    }


def embeds_raw(protocol) -> bool:
    """summary.report.embed_raw: embed every raw candidate in the report as a workbook."""
    settings = (protocol.get("summary") or {}).get("report") or {}
    return isinstance(settings, dict) and settings.get("embed_raw") is True


def save_compact_report(df, protocol, output_path, raw_df=None, csv_filename=None, raw_files=None):
    """Write the report; ``raw_files`` names the run's raw tables next to it (written with --raw).

    The raw candidates are embedded as a 100-row preview; the whole raw table only with
    summary.report.embed_raw: true (it made the report of a 200-kb Oligopaint design 66 MB).
    """
    data = build_report_data(df, protocol, raw_df, csv_filename)
    data["xlsxFilename"] = Path(data["csvFilename"]).with_suffix(".xlsx").name
    # A table longer than an Excel worksheet is not embedded (its TSV is next to the report).
    embed = lambda table: (base64.b64encode(workbook_bytes(table, protocol)).decode("ascii")
                           if table is not None and not exceeds_excel_rows(table) else None)
    data["xlsxData"] = embed(df)
    data["rawXlsxData"] = embed(raw_df) if embeds_raw(protocol) else None
    data["rawFiles"] = [Path(name).name for name in raw_files or [] if name]
    # Escape HTML-sensitive characters even inside the non-executable JSON block.
    payload = json.dumps(data, ensure_ascii=True, default=str, allow_nan=False).replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e")
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    optimized = "optimizer" in data
    html = (HTML.replace("$optimizer_css", OPTIMIZER_CSS if optimized else "")
            .replace("$optimizer_section", '<section id="optimization"></section>\n' if optimized else "")
            .replace("$optimizer_js", OPTIMIZER_JS if optimized else ""))
    path.write_text(html.replace("$payload", payload), encoding="utf-8")
    return path


OPTIMIZER_CSS = r'''
#optimization{font-variant-numeric:tabular-nums;overflow-wrap:anywhere}
#optimization article{margin-top:16px}
#optimization article+article{border-top:1px solid var(--line);padding-top:16px}
#optimization h3{margin:0;font-size:15px}
#optimization .head{margin-bottom:8px;flex-wrap:wrap;gap:6px}
#optimization select{max-width:100%;padding:4px 8px}
#optimization summary{font-size:13px;color:var(--accent);margin-top:10px}
#optimization .scroll{max-height:260px;margin-top:10px}
#optimization th{position:sticky;top:0;z-index:1;cursor:default}
#optimization :is(td,th){padding:7px 10px}
#opt-transcripts td:last-child{min-width:190px;white-space:normal}
.opt-metrics{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(140px,100%),1fr));gap:8px}
.opt-metrics .count{line-height:1.3}
.opt-legend{display:flex;flex-wrap:wrap;gap:4px 18px;margin-top:6px}
.opt-legend i{display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:6px}
.opt-stack{display:flex;overflow:hidden;border-radius:4px;margin-top:12px;height:9px}
.opt-range{position:relative;height:5px;background:#edf1f4;min-width:100px;border-radius:4px}
.opt-range i,.opt-range b{position:absolute;background:#83b4ad;height:100%;border-radius:4px}
.opt-range b{width:9px;height:9px;top:-2px;transform:translateX(-50%);background:var(--accent)}
'''

OPTIMIZER_JS = r'''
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
'''


HTML = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>U-Probe Design Report</title>
<style>
:root{--ink:#25313c;--muted:#73808d;--line:#e4eaf0;--accent:#176b65}*{box-sizing:border-box}body{margin:0;background:#f7f9fb;color:var(--ink);font:14px/1.6 system-ui,-apple-system,"Segoe UI",sans-serif}main{max-width:1120px;margin:40px auto;padding:0 28px}h1{font-size:28px;letter-spacing:-.7px;margin:8px 0;font-weight:650}h2{font-size:17px;margin:0}header,.head,.actions{display:flex;align-items:center;justify-content:space-between;gap:14px}.brand{color:var(--accent);letter-spacing:.06em;font-weight:750}.muted{color:var(--muted);font-size:12px}.cards{display:grid;grid-template-columns:repeat(3,1fr);gap:16px;margin:28px 0}.card,.panel,details.section{border:1px solid var(--line);border-radius:10px;background:white}.card{padding:20px 24px}.number{font-size:36px;font-weight:650;letter-spacing:-1px;margin:3px 0}.panel{padding:24px;margin-bottom:20px}.head{margin-bottom:18px}button,input,select{font:inherit;border:1px solid var(--line);background:white;border-radius:7px;padding:8px 12px;color:var(--ink)}button,select{cursor:pointer}button:hover{border-color:var(--accent)}button:disabled{opacity:.5;cursor:default}.primary{background:var(--accent);border-color:var(--accent);color:white}.flow{display:grid;grid-template-columns:repeat(3,1fr);gap:30px}.stage{position:relative}.stage:not(:last-child):after{content:'→';position:absolute;right:-22px;top:20px;color:#a4afbb}.count{font-size:26px;font-weight:600}.track{height:5px;background:#edf1f4;border-radius:4px;margin-top:12px}.bar{height:5px;background:#83b4ad;border-radius:4px}.quality{display:flex;gap:32px;flex-wrap:wrap;margin-top:22px;border-top:1px solid var(--line);padding-top:18px}.quality b{display:block;font-weight:550}.scroll{overflow:auto;max-width:100%}table{width:100%;border-collapse:collapse;font-size:13px;text-align:left}td,th{padding:12px 14px;border-bottom:1px solid var(--line);white-space:nowrap}th{color:var(--muted);font-size:12px;font-weight:550;background:#f8fafb;cursor:pointer}tbody tr:last-child td{border-bottom:0}.mono-cell{font-family:ui-monospace,Consolas,monospace}.sequence{background:#edf5f3;box-shadow:inset 1px 0 #d6e5e1,inset -1px 0 #d6e5e1;font-family:ui-monospace,Consolas,monospace}.sequence.target-sequence{background:#eef2fa;box-shadow:inset 1px 0 #dce3f0,inset -1px 0 #dce3f0}.good{color:var(--accent)}.warning{color:#99661a}.notice{border:1px solid #eddbb8;background:#fff9ee;padding:18px 22px;border-radius:9px;margin:24px 0;color:#81591e}.notice button{margin-top:10px}.hidden{display:none!important}details.section{padding:18px 24px;margin-bottom:12px}summary{cursor:pointer;font-weight:550}summary .muted{float:right;font-weight:400}.body{margin-top:20px}.pager{display:flex;justify-content:space-between;align-items:center;margin-top:16px}.pager button{margin-left:8px}.mono{font:12px/1.6 ui-monospace,Consolas,monospace;overflow-wrap:anywhere;white-space:pre-wrap;max-width:800px}pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px;background:#f7f9fb;padding:16px;border-radius:7px}.chart{display:flex;align-items:flex-end;gap:6px;height:150px;border-bottom:1px solid var(--line);margin-top:20px}.chart i{flex:1;background:#83b4ad;border-radius:3px 3px 0 0;min-height:1px}.axis{display:flex;justify-content:space-between;color:var(--muted);font-size:12px;margin-top:8px}footer{color:var(--muted);font-size:12px;padding:22px 0}dialog{border:1px solid var(--line);border-radius:12px;width:min(980px,96vw);padding:24px;color:var(--ink)}dialog::backdrop{background:#17323b66}.close{float:right}@media(max-width:700px){main{padding:0 16px;margin:20px auto}header{align-items:flex-start;flex-direction:column}.cards{gap:8px}.card{padding:12px}.number{font-size:28px}.panel{padding:18px}.quality{gap:16px}.head{flex-wrap:wrap}summary .muted{float:none;display:block}}@media print{body{background:white}button,input,select,.pager{display:none}main{max-width:none;margin:0}.panel,.card{break-inside:avoid}}
$optimizer_css</style></head><body><main>
<header><div><div class="brand">U-PROBE / DESIGN REPORT</div><h1 id="name"></h1><div class="muted" id="subtitle"></div><div class="muted hidden" id="conditions"></div></div><div class="actions"><button id="viewRaw" class="hidden">View raw</button><button class="primary" id="download">Download XLSX</button><button id="print">Print</button></div></header>
<div class="notice hidden" id="notice"><strong id="noticeTitle"></strong><div id="noticeText"></div></div>
<div class="cards"><div class="card"><div class="muted">Final probes</div><div class="number" id="final"></div><div class="muted" id="finalNote"></div></div><div class="card"><div class="muted">Target coverage</div><div class="number" id="coverage"></div><div class="muted" id="coverageNote"></div></div><div class="card"><div class="muted">Filter pass rate</div><div class="number" id="rate"></div><div class="muted" id="rateNote"></div></div></div>
<section class="panel"><div class="head"><h2>Selection overview</h2><span class="muted">Candidates to final results</span></div><div class="flow" id="flow"></div><div class="quality" id="quality"></div></section>
$optimizer_section<section class="panel"><div class="head"><h2>Target summary</h2><span class="muted">Targets with at least one final probe</span></div><div class="scroll" id="targets"></div></section>
<section class="panel"><div class="head"><div><h2>Final probes</h2><div class="muted">Scroll horizontally to view all fields; click a column to sort. Matching colors group sequences and their attributes.</div></div><input id="search" aria-label="Search final probes" placeholder="Search probes or targets"></div><div class="scroll" id="results"></div><div class="pager"><span class="muted" id="pageInfo"></span><div><button id="prev">Previous</button><button id="next">Next</button></div></div></section>
<details class="section" id="diagnostics"><summary>Filter diagnostics <span class="muted">Conditions and independent pass counts</span></summary><div class="body"><p class="muted">Each condition is checked independently on raw candidates. Rejection counts can overlap and must not be added together. Conditions for missing columns are skipped by the pipeline.</p><div class="scroll" id="filterTable"></div></div></details>
<details class="section"><summary>Quality statistics <span class="muted">One metric at a time</span></summary><div class="body"><select id="metric" aria-label="Quality metric"></select><p class="muted" id="statSummary"></p><div class="chart" id="chart"></div><div class="axis"><span id="low"></span><span id="high"></span></div><p class="muted">Final probes only. Hover over a bar for its interval and count.</p></div></details>
<footer>U-Probe · Final results and unfiltered candidates are reported separately. Identifiers and protocol values are retained as supplied.</footer>
</main><dialog id="rawDialog"><button class="close" id="closeRaw">Close</button><h2>Raw candidates</h2><p class="notice">Unfiltered candidates for troubleshooting. They are not passing probes. Preview shows up to 100 rows.</p><button id="downloadRaw">Download raw XLSX</button><p class="muted" id="rawSource"></p><div class="scroll" id="rawTable" style="max-height:55vh;margin-top:16px"></div></dialog>
<script type="application/json" id="report-data">$payload</script>
<script>
const data=JSON.parse(document.getElementById('report-data').textContent);
const el=id=>document.getElementById(id),text=(id,value)=>el(id).textContent=value;
const esc=value=>String(value??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const cellClass=c=>{const s=data.columnStyles[c];return s?' style="background:#'+s.background+'"'+(s.sequence?' class="mono-cell"':''):''};
const label=value=>String(value).replace(/[_.]/g,' ').replace(/\b\w/g,c=>c.toUpperCase());
const num=value=>value===null||value===undefined?'—':(Math.abs(Number(value))<0.005?0:Number(value)).toLocaleString('en-US',{maximumFractionDigits:2});
function table(columns,rows){return '<table><thead><tr>'+columns.map(c=>'<th>'+esc(label(c))+'</th>').join('')+'</tr></thead><tbody>'+rows.map(r=>'<tr>'+columns.map(c=>'<td'+cellClass(c)+'>'+esc(typeof r[c]==='object'&&r[c]!==null?JSON.stringify(r[c]):r[c]??'—')+'</td>').join('')+'</tr>').join('')+'</tbody></table>'}
function downloadWorkbook(encoded,filename){const bytes=Uint8Array.from(atob(encoded),c=>c.charCodeAt(0));const url=URL.createObjectURL(new Blob([bytes],{type:'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet'}));const a=document.createElement('a');a.href=url;a.download=filename;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)}
text('name',data.name);document.title='U-Probe · '+data.name;text('subtitle',data.genome+' · '+data.source+' · '+data.generated);
if(data.hybridization.length){el('conditions').classList.remove('hidden');text('conditions','Hybridization conditions: '+data.hybridization.join('; '))}
text('final',num(data.finalCount));text('finalNote',data.filtersConfigured?'After filtering and post-processing':'No filter conditions configured');
text('coverage',data.targetCount&&data.covered!==null?num(data.covered/data.targetCount*100)+'%':'—');text('coverageNote',data.covered!==null?num(data.covered)+' / '+num(data.targetCount)+' requested targets':'Target information unavailable');
text('rate',data.filtersConfigured&&data.rawCount>0&&data.filterCount!==null?num(data.filterCount/data.rawCount*100)+'%':'—');text('rateNote',!data.filtersConfigured?'Filtering not configured':data.filterCount===null?'Raw candidate counts unavailable':num(data.filterCount)+' / '+num(data.rawCount)+' candidates passed all conditions');
const stages=[['Raw candidates',data.rawCount],['Condition filters',data.filtersConfigured?data.filterCount:null],['Final probes',data.finalCount]];el('flow').innerHTML=stages.map(([name,count])=>'<div class="stage"><div class="muted">'+name+'</div><div class="count">'+num(count)+'</div><div class="track"><div class="bar" style="width:'+(data.rawCount>0&&count!==null?Math.min(100,count/data.rawCount*100):0)+'%"></div></div></div>').join('');
el('quality').innerHTML=data.metrics.map(m=>data.statistics.find(s=>s.name===m)).filter(Boolean).map(s=>'<div><span class="muted">'+esc(label(s.name))+'</span><b>'+num(s.median)+' '+esc(s.unit)+'</b><span class="muted">Median · '+num(s.min)+'–'+num(s.max)+'</span></div>').join('')||'<span class="muted">No numeric quality metrics available.</span>';
el('targets').innerHTML=data.targets.length?table(['target','raw_candidates','final_probes','status'],data.targets.map(t=>({target:t.target,raw_candidates:t.raw,final_probes:t.final,status:t.final===null?'Unavailable':t.final>0?'Covered':'No result'}))):'<p class="muted">Target information unavailable.</p>';
if(data.state!=='complete'){el('notice').classList.remove('hidden');text('noticeTitle',data.state==='empty'?'No final probes':'Some targets have no final probes');text('noticeText',data.state==='empty'?'No candidates remain after selection. Review filter diagnostics and raw candidates.':'Review targets with no result before using this design.');el('diagnostics').open=data.state==='empty'}
if(data.rawRows.length)el('viewRaw').classList.remove('hidden');
el('viewRaw').onclick=()=>{el('rawTable').innerHTML=table(data.rawColumns,data.rawRows.slice(0,100));el('rawDialog').showModal()};el('closeRaw').onclick=()=>el('rawDialog').close();el('downloadRaw').onclick=()=>downloadWorkbook(data.rawXlsxData,data.xlsxFilename.replace(/\.xlsx$/,'_raw.xlsx'));el('downloadRaw').disabled=!data.rawXlsxData;el('downloadRaw').classList.toggle('hidden',!data.rawXlsxData);
el('rawSource').innerHTML=data.rawXlsxData?'':data.rawFiles.length?'All '+num(data.rawCount)+' candidates: '+data.rawFiles.map(f=>'<a href="'+encodeURI(f)+'">'+esc(f)+'</a>').join(', ')+', next to this report.':'The '+num(data.rawCount)+' raw candidates were not saved: run uprobe with --raw to write them next to this report, or set summary.report.embed_raw: true to embed them in it.';
el('download').disabled=!data.rows.length||!data.xlsxData;el('download').onclick=()=>downloadWorkbook(data.xlsxData,data.xlsxFilename);el('print').onclick=()=>window.print();
el('filterTable').innerHTML=(data.diagnostics.length?table(['metric','condition','passed','rejected'],data.diagnostics):'<p class="muted">No filter conditions configured.</p>')+(data.postProcessStages?.length?'<h3>Post-processing steps</h3><p class="muted">Sequential counts from raw candidates to final probes.</p>'+table(['stage','before','after','removed'],data.postProcessStages):'');
let page=0,sortColumn=null,ascending=true;function renderRows(){const query=el('search').value.toLowerCase();let rows=data.rows.filter(r=>data.columns.some(c=>String(r[c]??'').toLowerCase().includes(query)));if(sortColumn)rows.sort((a,b)=>{const av=a[sortColumn],bv=b[sortColumn];return (typeof av==='number'&&typeof bv==='number'?av-bv:String(av??'').localeCompare(String(bv??'')))*(ascending?1:-1)});const pages=Math.max(1,Math.ceil(rows.length/20));page=Math.min(page,pages-1);const visible=rows.slice(page*20,page*20+20);el('results').innerHTML='<table><thead><tr>'+data.tableColumns.map(c=>'<th data-column="'+esc(c)+'">'+esc(label(c))+'</th>').join('')+'</tr></thead><tbody>'+visible.map(r=>'<tr>'+data.tableColumns.map(c=>'<td'+cellClass(c)+'>'+esc(typeof r[c]==='object'&&r[c]!==null?JSON.stringify(r[c]):r[c]??'—')+'</td>').join('')+'</tr>').join('')+'</tbody></table>'+(rows.length?'':'<p class="muted">No probes to display.</p>');text('pageInfo',num(rows.length)+' probes · Page '+(page+1)+' / '+pages);el('prev').disabled=page===0;el('next').disabled=page>=pages-1;el('results').querySelectorAll('[data-column]').forEach(th=>th.onclick=()=>{const c=th.dataset.column;ascending=sortColumn===c?!ascending:true;sortColumn=c;page=0;renderRows()})}
el('search').oninput=()=>{page=0;renderRows()};el('prev').onclick=()=>{page--;renderRows()};el('next').onclick=()=>{page++;renderRows()};renderRows();
el('metric').innerHTML=data.statistics.map((s,i)=>'<option value="'+i+'">'+esc(label(s.name))+'</option>').join('');function histogram(){const s=data.statistics[Number(el('metric').value)];if(!s){text('statSummary','No statistics available.');return}text('statSummary','Median '+num(s.median)+' '+s.unit+' · Range '+num(s.min)+'–'+num(s.max));const max=Math.max(...s.bins.map(b=>b.count),1);el('chart').innerHTML=s.bins.map(b=>'<i title="'+esc(b.label+': '+b.count+' probes')+'" style="height:'+b.count/max*140+'px"></i>').join('');text('low',num(s.min)+' '+s.unit);text('high',num(s.max)+' '+s.unit)}el('metric').onchange=histogram;histogram();
$optimizer_js</script></body></html>'''
