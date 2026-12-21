"""Self-contained SVG x-range controls for exported Matplotlib figures."""
import base64
import json
from pathlib import Path
import re


def zoomable_plot(fig, name, output):
    from IPython.display import display
    output = Path(output)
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
    limits = [list(ax.get_xlim()) for ax in fig.axes]
    lo = min(x[0] for x in limits)
    hi = max(x[1] for x in limits)
    identifier = 'zoom-' + name
    settings = {'id': identifier, 'prefix': prefix, 'limits': limits, 'lo': lo, 'hi': hi}
    script = r'''
(()=>{
const cfg=CONFIG,root=document.getElementById(cfg.id),svg=root.querySelector('svg');
const controls=document.createElement('div');controls.style.cssText='display:flex;flex-wrap:wrap;gap:1em;align-items:center;margin:.5em 0';
controls.innerHTML='<span>X range / Å</span><label>From <input type="range" step="0.02" aria-label="Lower x-axis limit"></label><label>To <input type="range" step="0.02" aria-label="Upper x-axis limit"></label><output aria-live="polite"></output><button type="button">Full range</button>';
root.insertBefore(controls,svg);const inputs=controls.querySelectorAll('input'),readout=controls.querySelector('output');
inputs.forEach((s,i)=>{s.min=cfg.lo;s.max=cfg.hi;s.value=i?cfg.hi:cfg.lo;});
const panels=cfg.limits.map((limits,i)=>{
 const axis=svg.querySelector('[id="'+cfg.prefix+'axes_'+(i+1)+'"]');
 const clipped=[...axis.querySelectorAll('[clip-path]')].filter(n=>{for(let p=n.parentElement;p&&p!==axis;p=p.parentElement)if((p.id||'').includes('matplotlib.axis_'))return false;return true;});
 const clip=clipped[0].getAttribute('clip-path').match(/#([^)]*)/)[1],rect=svg.querySelector('[id="'+clip+'"] rect');
 const left=+rect.getAttribute('x'),width=+rect.getAttribute('width');
 const paths=[],uses=[];
 for(const n of clipped){
  for(const p of (n.tagName.toLowerCase()==='path'?[n]:n.querySelectorAll('path'))){const d=p.getAttribute('d')||'';if(!/[CQASTHVZ]/i.test(d))paths.push({node:p,d});}
  for(const u of (n.tagName.toLowerCase()==='use'?[n]:n.querySelectorAll('use')))uses.push({node:u,x:+u.getAttribute('x')});
 }
 const ticks=[...axis.querySelectorAll('g')].filter(g=>(g.id||'').includes('xtick_')).map(g=>g.querySelector('text')).filter(Boolean).map(t=>({node:t,value:parseFloat(t.textContent.replace('−','-'))})).filter(t=>Number.isFinite(t.value));
 return {limits,left,width,paths,uses,ticks};
});
function draw(){
 let a=+inputs[0].value,b=+inputs[1].value;
 if(b-a<.16){b=Math.min(cfg.hi,a+.16);a=Math.max(cfg.lo,b-.16);inputs[0].value=a;inputs[1].value=b;}
 readout.textContent=a.toFixed(2)+'–'+b.toFixed(2)+' Å';
 panels.forEach(p=>{
  const [xmin,xmax]=p.limits;
  const map=x=>p.left+(((x-p.left)/p.width)*(xmax-xmin)+xmin-a)/(b-a)*p.width;
  for(const q of p.paths){let k=0;q.node.setAttribute('d',q.d.replace(/[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?/g,n=>String(k++%2?+n:map(+n))));}
  p.uses.forEach(q=>q.node.setAttribute('x',map(q.x)));
  p.ticks.forEach(t=>{const x=a+(t.value-xmin)/(xmax-xmin)*(b-a);t.node.textContent=x.toFixed(2);});
 });
}
inputs.forEach(s=>s.addEventListener('input',draw));controls.querySelector('button').addEventListener('click',()=>{inputs[0].value=cfg.lo;inputs[1].value=cfg.hi;draw();});draw();
})();
'''.replace('CONFIG', json.dumps(settings))
    html = f'<div id="{identifier}" class="eds-zoom-plot">{svg}</div><script>{script}</script>'
    display({'text/html': html, 'image/png': base64.b64encode((output / f'{name}.png').read_bytes()).decode()}, raw=True)
