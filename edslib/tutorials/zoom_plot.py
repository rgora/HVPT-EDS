"""Self-contained SVG x/y range controls for exported Matplotlib figures."""
import base64
import json
from pathlib import Path
import re


def zoomable_plot(fig, name, output):
    from IPython.display import display
    output = Path(output)
    for ax in fig.axes:
        if ax.get_xscale() != 'linear' or ax.get_yscale() != 'linear':
            raise ValueError('The SVG range controls require linear axes.')
    for ax in fig.axes:
        ax.tick_params(axis='y', labelleft=True)
    fig.tight_layout()
    for suffix in ('svg', 'pdf', 'png'):
        fig.savefig(output / f'{name}.{suffix}', bbox_inches='tight')
    svg = (output / f'{name}.svg').read_text()
    prefix = 'zoom-' + name + '-'
    for identifier in re.findall(r'\bid="([^"]+)"', svg):
        svg = svg.replace('id="'+identifier+'"', 'id="'+prefix+identifier+'"')
        svg = svg.replace('#'+identifier+'"', '#'+prefix+identifier+'"')
        svg = svg.replace('#'+identifier+')', '#'+prefix+identifier+')')
    svg = svg[svg.index('<svg'):]
    svg = svg.replace('<svg ', '<svg style="width:100%;height:auto" ', 1)
    panels = [dict(x=list(ax.get_xlim()), y=list(ax.get_ylim()),
                   title=ax.get_title() or f'Panel {i+1}', ylabel=ax.get_ylabel())
              for i, ax in enumerate(fig.axes)]
    lo = min(p['x'][0] for p in panels)
    hi = max(p['x'][1] for p in panels)
    identifier = 'zoom-' + name
    settings = {'id': identifier, 'prefix': prefix, 'panels': panels, 'lo': lo, 'hi': hi}
    script = r'''
(()=>{
const cfg=CONFIG,root=document.getElementById(cfg.id),svg=root.querySelector('svg');
const controls=document.createElement('div');controls.style.cssText='display:flex;flex-direction:column;gap:.5em;margin:.5em 0;font:14px system-ui';
function row(label){const r=document.createElement('div');r.style.cssText='display:flex;flex-wrap:wrap;gap:1em;align-items:center';const t=document.createElement('span');t.textContent=label;r.appendChild(t);controls.appendChild(r);return r;}
function slider(parent,label,aria){const l=document.createElement('label');l.textContent=label+' ';const s=document.createElement('input');s.type='range';s.step='any';s.setAttribute('aria-label',aria);l.appendChild(s);parent.appendChild(l);return s;}
function output(parent){const o=document.createElement('output');o.setAttribute('aria-live','polite');parent.appendChild(o);return o;}
const xr=row('X range / Å (all panels)'),xi=[slider(xr,'From','Lower x-axis limit'),slider(xr,'To','Upper x-axis limit')],xo=output(xr);
const yr=row('Y range'),pick=document.createElement('select');pick.setAttribute('aria-label','Panel for y-axis range');
cfg.panels.forEach((p,i)=>{const o=document.createElement('option');o.value=i;o.textContent=(i+1)+'. '+p.title;pick.appendChild(o);});pick.value='0';if(cfg.panels.length>1)yr.appendChild(pick);
const yi=[slider(yr,'From','Lower y-axis limit'),slider(yr,'To','Upper y-axis limit')],yo=output(yr);
const reset=document.createElement('button');reset.type='button';reset.textContent='Full range';xr.appendChild(reset);root.insertBefore(controls,svg);
xi.forEach((s,i)=>{s.min=cfg.lo;s.max=cfg.hi;s.value=i?cfg.hi:cfg.lo;});
const panels=cfg.panels.map((limits,i)=>{
 const axis=svg.querySelector('[id="'+cfg.prefix+'axes_'+(i+1)+'"]');
 const clipped=[...axis.querySelectorAll('[clip-path]')].filter(n=>{for(let p=n.parentElement;p&&p!==axis;p=p.parentElement)if((p.id||'').includes('matplotlib.axis_'))return false;return true;});
 const clip=clipped[0].getAttribute('clip-path').match(/#([^)]*)/)[1],rect=svg.querySelector('[id="'+clip+'"] rect');
 const left=+rect.getAttribute('x'),width=+rect.getAttribute('width'),top=+rect.getAttribute('y'),height=+rect.getAttribute('height');
 const paths=[],uses=[];
 for(const n of clipped){
  for(const p of (n.tagName.toLowerCase()==='path'?[n]:n.querySelectorAll('path'))){const d=p.getAttribute('d')||'';if(!/[CQASTHVZ]/i.test(d))paths.push({node:p,d});}
  for(const u of (n.tagName.toLowerCase()==='use'?[n]:n.querySelectorAll('use')))uses.push({node:u,x:+u.getAttribute('x'),y:+u.getAttribute('y')});
 }
 function ticks(kind){return [...axis.querySelectorAll('g')].filter(g=>(g.id||'').includes(kind+'tick_')).map(g=>g.querySelector('text')).filter(Boolean).map(t=>({node:t,text:t.textContent,value:parseFloat(t.textContent.replace('−','-'))})).filter(t=>Number.isFinite(t.value));}
 return {limits,y:[...limits.y],left,width,top,height,paths,uses,xticks:ticks('x'),yticks:ticks('y')};
});
function syncY(){const p=panels[+pick.value];yi.forEach((s,i)=>{s.min=p.limits.y[0];s.max=p.limits.y[1];s.value=p.y[i];});yo.textContent=p.y.map(v=>v.toFixed(3)).join('–')+' · '+p.limits.ylabel;}
function clamp(inputs,lo,hi){let a=+inputs[0].value,b=+inputs[1].value;const gap=(hi-lo)/500;if(b-a<gap){b=Math.min(hi,a+gap);a=Math.max(lo,b-gap);inputs[0].value=a;inputs[1].value=b;}return [a,b];}
function draw(){
 const [a,b]=clamp(xi,cfg.lo,cfg.hi);xo.textContent=a.toFixed(2)+'–'+b.toFixed(2)+' Å';
 panels.forEach(p=>{
  const [xmin,xmax]=p.limits.x,[ymin,ymax]=p.limits.y,[c,d]=p.y;
  const mapX=x=>p.left+(((x-p.left)/p.width)*(xmax-xmin)+xmin-a)/(b-a)*p.width;
  const mapY=y=>p.top+(d-(ymax-(y-p.top)/p.height*(ymax-ymin)))/(d-c)*p.height;
  const original=a===xmin&&b===xmax&&c===ymin&&d===ymax;
  for(const q of p.paths){let k=0;q.node.setAttribute('d',original?q.d:q.d.replace(/[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?/g,n=>String(k++%2?mapY(+n):mapX(+n))));}
  p.uses.forEach(q=>{q.node.setAttribute('x',original?q.x:mapX(q.x));q.node.setAttribute('y',original?q.y:mapY(q.y));});
  p.xticks.forEach(t=>{t.node.textContent=a===xmin&&b===xmax?t.text:(a+(t.value-xmin)/(xmax-xmin)*(b-a)).toFixed(2);});
  p.yticks.forEach(t=>{t.node.textContent=c===ymin&&d===ymax?t.text:(c+(t.value-ymin)/(ymax-ymin)*(d-c)).toFixed(3);});
 });
}
xi.forEach(s=>s.addEventListener('input',draw));
yi.forEach(s=>s.addEventListener('input',()=>{const p=panels[+pick.value];p.y=clamp(yi,...p.limits.y);yo.textContent=p.y.map(v=>v.toFixed(3)).join('–')+' · '+p.limits.ylabel;draw();}));
pick.addEventListener('change',syncY);
reset.addEventListener('click',()=>{xi[0].value=cfg.lo;xi[1].value=cfg.hi;panels.forEach(p=>p.y=[...p.limits.y]);syncY();draw();});syncY();draw();
})();
'''.replace('CONFIG', json.dumps(settings))
    html = f'<div id="{identifier}" class="eds-zoom-plot">{svg}</div><script>{script}</script>'
    display({'text/html': html, 'image/png': base64.b64encode((output / f'{name}.png').read_bytes()).decode()}, raw=True)
