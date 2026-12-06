/** Small, dependency-free SVG figures for the simulation companion. */
export const COLORS = Object.freeze({teal:'#13746b',mint:'#52b5a4',coral:'#cf735c',amber:'#b77a28',ink:'#243d46',slate:'#8b9ca3',light:'#dce5e1'});
const esc = value => String(value).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
export const number = (n, digits = 3) => !Number.isFinite(n) ? '—' : n !== 0 && (Math.abs(n) < 0.001 || Math.abs(n) >= 100000) ? n.toExponential(2) : n.toLocaleString('en-US', {maximumFractionDigits:digits});
export const percent = (n, digits = 1) => !Number.isFinite(n) ? '—' : `${(n*100).toFixed(digits)}%`;

function ticks(domain, log, count = 5) {
  const [low,high]=domain;
  if(log) {
    const first=Math.ceil(Math.log10(low)),last=Math.floor(Math.log10(high));
    const out=[];
    for(let e=first;e<=last;e++) out.push(10**e);
    if(out.length>=2 && out.length<=8) return out;
    return Array.from({length:count},(_,i)=>10**(Math.log10(low)+(Math.log10(high)-Math.log10(low))*i/(count-1)));
  }
  return Array.from({length:count},(_,i)=>low+(high-low)*i/(count-1));
}

function extent(values, log=false, pad=true) {
  const clean=values.filter(v=>Number.isFinite(v)&&(!log||v>0));
  if(!clean.length) return log?[0.001,1]:[0,1];
  let lo=Math.min(...clean),hi=Math.max(...clean);
  if(lo===hi){const margin=Math.max(Math.abs(lo)*0.2,0.01);return log?[Math.max(lo/2,1e-12),hi*2]:[lo-margin,hi+margin];}
  if(pad&&!log){const margin=(hi-lo)*0.08;lo-=margin;hi+=margin;}
  if(pad&&log){lo/=1.25;hi*=1.25;}
  return [lo,hi];
}

export function lineChart(target, options) {
  const el=typeof target==='string'?document.getElementById(target):target;
  if(!el)return;
  const {series=[],xLabel='',yLabel='',xLog=false,yLog=false,references=[],bands=[],xFormat=number,yFormat=number,height=320,title='Simulation figure',description='',legend=true}=options;
  const w=Math.max(320,Math.round(el.getBoundingClientRect().width||760)),h=height,m={l:68,r:24,t:28,b:62},pw=w-m.l-m.r,ph=h-m.t-m.b;
  const points=series.flatMap(s=>s.data||[]);
  const xd=options.xDomain||extent(points.map(p=>p.x),xLog,false);
  const yd=options.yDomain||extent(points.map(p=>p.y),yLog,true);
  const transform=(v,log)=>log?Math.log10(v):v;
  const scale=(v,d,a,span,log)=>a+span*(transform(v,log)-transform(d[0],log))/(transform(d[1],log)-transform(d[0],log));
  const x=v=>scale(v,xd,m.l,pw,xLog),y=v=>scale(v,yd,h-m.b,-ph,yLog);
  const valid=p=>p&&Number.isFinite(p.x)&&Number.isFinite(p.y)&&(!xLog||p.x>0)&&(!yLog||p.y>0);
  const clipId=`clip-${el.id}`;
  let out=`<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="${esc(title)}"><title>${esc(title)}</title><desc>${esc(description||`${yLabel} against ${xLabel}. Change the experiment controls to recompute this figure.`)}</desc><defs><clipPath id="${clipId}"><rect x="${m.l}" y="${m.t}" width="${pw}" height="${ph}"/></clipPath></defs>`;
  for(const b of bands) out+=`<rect x="${x(Math.max(xd[0],b.from))}" y="${m.t}" width="${Math.max(0,x(Math.min(xd[1],b.to))-x(Math.max(xd[0],b.from)))}" height="${ph}" fill="${b.color||COLORS.light}" opacity="${b.opacity||0.35}"/>`;
  for(const t of ticks(yd,yLog))out+=`<line x1="${m.l}" x2="${w-m.r}" y1="${y(t)}" y2="${y(t)}" stroke="#e5ebe7"/><text x="${m.l-12}" y="${y(t)+4}" text-anchor="end" class="axis-tick">${esc(yFormat(t))}</text>`;
  for(const t of ticks(xd,xLog))out+=`<line x1="${x(t)}" x2="${x(t)}" y1="${h-m.b}" y2="${h-m.b+5}" stroke="#bbc9c3"/><text x="${x(t)}" y="${h-m.b+23}" text-anchor="middle" class="axis-tick">${esc(xFormat(t))}</text>`;
  out+=`<line x1="${m.l}" x2="${w-m.r}" y1="${h-m.b}" y2="${h-m.b}" stroke="#bbc9c3"/><text x="${m.l}" y="16" class="axis-label">${esc(yLabel)}</text><text x="${m.l+pw/2}" y="${h-8}" text-anchor="middle" class="axis-label">${esc(xLabel)}</text>`;
  for(const r of references){
    const horizontal=Number.isFinite(r.y),v=horizontal?r.y:r.x;
    if(!Number.isFinite(v)|| (horizontal&&yLog&&v<=0)||(!horizontal&&xLog&&v<=0))continue;
    const pos=horizontal?y(v):x(v);
    if(horizontal?(pos<m.t||pos>h-m.b):(pos<m.l||pos>w-m.r))continue;
    out+=horizontal?`<line x1="${m.l}" x2="${w-m.r}" y1="${pos}" y2="${pos}" stroke="${r.color||COLORS.slate}" stroke-dasharray="5 5"/>`:`<line x1="${pos}" x2="${pos}" y1="${m.t}" y2="${h-m.b}" stroke="${r.color||COLORS.slate}" stroke-dasharray="5 5"/>`;
    if(r.label)out+=`<text x="${horizontal?w-m.r-4:Math.min(pos+7,w-m.r-120)}" y="${horizontal?pos-7:m.t+12}" text-anchor="${horizontal?'end':'start'}" class="reference-label" fill="${r.color||COLORS.slate}">${esc(r.label)}</text>`;
  }
  out+=`<g clip-path="url(#${clipId})">`;
  series.forEach((s,i)=>{
    let path='',drawing=false;
    for(const p of s.data||[]){if(!valid(p)){drawing=false;continue;}path+=`${drawing?'L':'M'}${x(p.x).toFixed(2)},${y(p.y).toFixed(2)} `;drawing=true;}
    out+=`<path d="${path}" fill="none" stroke="${s.color||Object.values(COLORS)[i%6]}" stroke-width="${s.width||2.5}" stroke-linejoin="round" stroke-linecap="round" opacity="${s.opacity??1}"${s.dash?' stroke-dasharray="6 5"':''}/>`;
    if(s.dots) for(const p of s.data||[]) if(valid(p))out+=`<circle cx="${x(p.x)}" cy="${y(p.y)}" r="${s.dots===true?3:s.dots}" fill="${s.color||COLORS.teal}" stroke="white" stroke-width="1.5"><title>${esc(s.name||'Value')}: ${esc(xFormat(p.x))}, ${esc(yFormat(p.y))}</title></circle>`;
  });
  out+='</g></svg>';
  if(legend)out+=`<div class="chart-legend">${series.filter(s=>s.name).map(s=>`<span class="legend-item"><span class="legend-dot${s.dash?' dashed':''}" style="--legend-color:${s.color||COLORS.teal}"></span>${esc(s.name)}</span>`).join('')}</div>`;
  el.innerHTML=out;
  el.classList.add('chart');
  const hoverSeries=series.filter(s=>s.name&&s.data?.length);
  if(!hoverSeries.length)return;
  const tip=document.createElement('div');tip.className='chart-tooltip';tip.hidden=true;el.append(tip);
  const svg=el.querySelector('svg');
  svg.addEventListener('pointermove',event=>{
    if(event.pointerType==='touch')return;
    const pt=svg.createSVGPoint();pt.x=event.clientX;pt.y=event.clientY;
    const local=pt.matrixTransform(svg.getScreenCTM().inverse());
    if(local.x<m.l||local.x>w-m.r||local.y<m.t||local.y>h-m.b){tip.hidden=true;return;}
    const at=transform(xd[0],xLog)+(local.x-m.l)/pw*(transform(xd[1],xLog)-transform(xd[0],xLog));
    const closest=hoverSeries.map(s=>{let point=null,dist=Infinity;for(const p of s.data){if(!valid(p))continue;const d=Math.abs(transform(p.x,xLog)-at);if(d<dist){point=p;dist=d;}}return {s,point};}).filter(v=>v.point);
    tip.innerHTML=closest.slice(0,5).map(({s,point})=>`<div><i style="background:${s.color||COLORS.teal}"></i>${esc(s.name)} <b>${esc(yFormat(point.y))}</b></div>`).join('')+`<small>${esc(xLabel)}: ${closest.length?esc(xFormat(closest[0].point.x)):''}</small>`;
    tip.hidden=false;const rect=el.getBoundingClientRect();
    tip.style.left=`${Math.max(4,Math.min(event.clientX-rect.left+14,rect.width-tip.offsetWidth-6))}px`;
    tip.style.top=`${Math.max(4,event.clientY-rect.top-tip.offsetHeight-12)}px`;
  });
  svg.addEventListener('pointerleave',()=>{tip.hidden=true;});
}

export function barChart(target,{labels,series,yLabel='',title='Allocation comparison',percentAxis=false,height=320}){
  const el=document.getElementById(target);if(!el)return;
  const w=Math.max(320,Math.round(el.getBoundingClientRect().width||760)),h=height,m={l:66,r:20,t:28,b:55},pw=w-m.l-m.r,ph=h-m.t-m.b;
  const max=Math.max(1e-12,...series.flatMap(s=>s.values).filter(Number.isFinite))*1.14;
  const y=v=>h-m.b-v/max*ph,group=pw/labels.length,bw=Math.min(34,group*.72/series.length);
  const format=percentAxis?percent:number;
  let out=`<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="${esc(title)}"><title>${esc(title)}</title><text x="${m.l}" y="16" class="axis-label">${esc(yLabel)}</text>`;
  for(const t of ticks([0,max],false))out+=`<line x1="${m.l}" x2="${w-m.r}" y1="${y(t)}" y2="${y(t)}" stroke="#e5ebe7"/><text x="${m.l-10}" y="${y(t)+4}" text-anchor="end" class="axis-tick">${esc(format(t))}</text>`;
  labels.forEach((label,j)=>{
    const cx=m.l+group*(j+.5);
    out+=`<text x="${cx}" y="${h-m.b+23}" text-anchor="middle" class="axis-tick">${esc(label)}</text>`;
    series.forEach((s,k)=>{const value=s.values[j];if(!Number.isFinite(value))return;out+=`<rect x="${cx-bw*series.length/2+k*bw+1}" y="${y(value)}" width="${Math.max(1,bw-2)}" height="${Math.max(0,h-m.b-y(value))}" rx="3" fill="${s.color}" opacity=".95"><title>${esc(label)} · ${esc(s.name)}: ${esc(format(value))}</title></rect>`;});
  });
  out+=`</svg><div class="chart-legend">${series.map(s=>`<span class="legend-item"><span class="legend-dot" style="--legend-color:${s.color}"></span>${esc(s.name)}</span>`).join('')}</div>`;
  el.innerHTML=out;el.classList.add('chart');
}

export function histogram(target,bins,{threshold=0}={}){
  const el=document.getElementById(target);if(!el)return;
  const w=Math.max(320,Math.round(el.getBoundingClientRect().width||760)),h=290,m={l:65,r:24,t:28,b:58},pw=w-m.l-m.r,ph=h-m.t-m.b;
  const max=Math.max(1,...bins.map(b=>b.count)),dx=bins.length>1?bins[1].x-bins[0].x:.01;
  const low=bins[0].x-dx/2,high=bins.at(-1).x+dx/2;
  const x=v=>m.l+(v-low)/(high-low)*pw,y=v=>h-m.b-v/max*ph;
  let out=`<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="Distribution of simulated terminal log-capitalization gaps"><title>Simulated terminal gaps</title><text x="${m.l}" y="16" class="axis-label">Number of terminal draws</text>`;
  for(const t of ticks([0,max],false))out+=`<line x1="${m.l}" x2="${w-m.r}" y1="${y(t)}" y2="${y(t)}" stroke="#e5ebe7"/><text x="${m.l-10}" y="${y(t)+4}" text-anchor="end" class="axis-tick">${number(t,0)}</text>`;
  for(const b of bins)out+=`<rect x="${x(b.x-dx/2)+1}" y="${y(b.count)}" width="${pw/bins.length-2}" height="${h-m.b-y(b.count)}" fill="${b.x>=threshold?COLORS.teal:COLORS.slate}" rx="2"><title>Gap ${percent(b.x)}: ${b.count} draws</title></rect>`;
  if(threshold>=low&&threshold<=high)out+=`<line x1="${x(threshold)}" x2="${x(threshold)}" y1="${m.t}" y2="${h-m.b}" stroke="${COLORS.coral}" stroke-dasharray="5 5"/><text x="${Math.min(x(threshold)+7,w-m.r-115)}" y="${m.t+13}" class="reference-label" fill="${COLORS.coral}">Inclusion threshold</text>`;
  for(const t of ticks([low,high],false))out+=`<text x="${x(t)}" y="${h-m.b+23}" text-anchor="middle" class="axis-tick">${percent(t,0)}</text>`;
  out+=`<text x="${m.l+pw/2}" y="${h-7}" text-anchor="middle" class="axis-label">Terminal log-capitalization gap Dᵣ</text></svg>`;
  el.innerHTML=out;el.classList.add('chart');
}
