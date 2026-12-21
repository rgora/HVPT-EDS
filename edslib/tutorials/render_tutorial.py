#!/usr/bin/env python3
"""Render the executed notebook and an interactive, precomputed component explorer."""
import argparse
import html
import json
from pathlib import Path
import shutil
import zipfile

from bs4 import BeautifulSoup
import nbformat
from nbconvert import HTMLExporter

HERE = Path(__file__).resolve().parent
EDSLIB_KEYS = ["EDS ELST10 ENERGY", "EDS EXCH HL ENERGY", "EDS DEL HF ENERGY",
               "EDS DISP20 ENERGY", "EDS EXCH-DEL2 ENERGY"]
SAPT_KEYS = ["SAPT ELST ENERGY", "SAPT EXCH ENERGY", "SAPT IND ENERGY",
             "SAPT DISP20 ENERGY", "SAPT EXCH-DISP20 ENERGY"]


def render(output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    notebook = HERE / "EDS_and_SAPT_distance_scans.ipynb"
    nb = nbformat.read(notebook, as_version=4)
    assert all(c.get("execution_count") is not None for c in nb.cells if c.cell_type == "code")
    assert not any(o.output_type == "error" for c in nb.cells if c.cell_type == "code" for o in c.outputs)
    document, _ = HTMLExporter(template_name="lab").from_notebook_node(nb)
    soup = BeautifulSoup(document, "html.parser")
    soup.html["lang"] = "en"
    soup.title.string = "EDS, SCS-MP2 and response SAPT(DFT): intermolecular scans"
    for input_div in soup.select("div.jp-CodeCell div.jp-InputArea"):
        details = soup.new_tag("details", attrs={"class": "eds-code"})
        summary = soup.new_tag("summary")
        summary.string = "Show Python code"
        details.append(summary)
        input_div.wrap(details)
    data = json.loads((HERE / "eds_sapt_reference.json").read_text())
    simplified = []
    stacking = json.loads((HERE / "stacking_reference.json").read_text())
    for row in data["rows"] + stacking["rows"]:
        sapt_values = [row["sapt"][k] for k in SAPT_KEYS]
        assert abs(sum(sapt_values) - row["sapt"]["SAPT TOTAL ENERGY"]) < 1e-8
        assert abs(sum(sapt_values[3:5]) - row["sapt"]["SAPT DISP ENERGY"]) < 1e-8
        omitted = row["eds"]["EDS ELST12 RESP ENERGY"]
        assert abs(sum(row["eds"][k] for k in EDSLIB_KEYS) + omitted
                   - row["eds"]["EDS MP2 TOTAL ENERGY"]) < 1e-8
        simplified.append({"system": row["system"], "R": row["R_angstrom"],
                           "eds": [row["eds"][k] * 627.5094740631 for k in EDSLIB_KEYS],
                           "sapt": [v * 627.5094740631 for v in sapt_values],
                           "eds_omitted_el12": omitted * 627.5094740631,
                           "eds_total": row["eds"]["EDS MP2 TOTAL ENERGY"] * 627.5094740631,
                           "sapt_total": row["sapt"]["SAPT TOTAL ENERGY"] * 627.5094740631,
                           "s2": row["spin_reference"]["s2"]})
    panel = '''
<style>
body.jp-Notebook{max-width:1280px;margin:0 auto!important}.eds-companion{max-width:1100px;margin:2rem auto;padding:1.6rem;background:#f6f9fc;border:1px solid #d5e0ec;border-radius:12px;color:#213247;font:16px/1.6 system-ui,sans-serif}
.eds-companion h1{font-size:clamp(1.6rem,4vw,2.4rem);line-height:1.2}.eds-companion a{color:#245b91}.eds-links{display:flex;flex-wrap:wrap;gap:.7rem}.eds-links a{border:1px solid #b7cadd;border-radius:7px;padding:.4rem .8rem;text-decoration:none;background:white}
.eds-controls{display:flex;flex-wrap:wrap;gap:1.5rem;align-items:center;margin:1.3rem 0}.eds-controls label{display:flex;gap:.6rem;align-items:center}.eds-controls select{padding:.35rem;font:inherit}.eds-controls input[type=range]{width:min(35vw,300px)}#eds-inspector{display:block;width:100%;height:auto;background:white;border-radius:8px}.eds-small{font-size:.87rem;color:#4d6074}
.eds-code>summary{cursor:pointer;color:#245b91;padding:.5rem;border:1px solid #d5e0ec;border-radius:5px;margin:.3rem 0}.eds-footer{text-align:center;margin:3rem;padding:1.5rem;font:16px system-ui}.eds-footer a{color:#245b91}
</style>
<header class="eds-companion">
<p class="eds-small">THEORETICAL CHEMISTRY · edslib 1.1.0 · Psi4 1.11</p>
<h1>What holds a molecular complex together?</h1>
<p>Explore water, HO₂···H₂O and parallel-displaced benzene, then work through the executed Jupyter tutorial below. The diagrams use calculated reference data; moving the slider does not launch a new electronic-structure calculation.</p>
<nav class="eds-links" aria-label="Tutorial resources">
<a href="https://colab.research.google.com/github/rgora/HVPT-EDS/blob/main/edslib/tutorials/EDS_and_SAPT_distance_scans.ipynb">Open in Google Colab</a>
<a href="EDS_and_SAPT_distance_scans.ipynb" download>Download the notebook</a>
<a href="eds-sapt-tutorial.zip" download>Download notebook, code and data</a>
<a href="https://github.com/rgora/HVPT-EDS/tree/main/edslib/tutorials">View source on GitHub</a>
</nav>
<h2>Explore the calculated components</h2>
<div class="eds-controls">
<label>Complex <select id="eds-system"><option value="water_dimer">Water dimer · RHF</option><option value="ho2_water">HO₂···H₂O · UHF</option><option value="benzene_pd">Benzene stacking · RHF</option></select></label>
<label>Separation R <input id="eds-distance" type="range" min="0" max="8" value="3" step="1" aria-label="Intermolecular separation"><output id="eds-r"></output></label>
<label><input id="eds-scale" type="checkbox">Fixed energy scale</label>
</div>
<svg id="eds-inspector" viewBox="0 0 1400 420" role="img" aria-label="EDS and SAPT component energies at the selected distance"></svg>
<p id="eds-numbers" aria-live="polite"></p>
<p class="eds-small">Energies in kcal mol⁻¹. Five corresponding sectors are compared: electrostatics, exchange, HF delocalisation / grouped SAPT induction, direct dispersion, and the EDS exchange–delocalisation residual / SAPT exchange-dispersion. The relaxed EDS electrostatic correlation correction E<sub>EL,R</sub><sup>(12)</sup> is omitted here because SAPT0 has no intramonomer correlation. The displayed EDS bars therefore do not sum to CP-MP2; the omitted value is reported above. The five SAPT0 bars sum to SAPT0. Sector correspondence does not imply equal definitions. Symbols match the equations below; hover over a bar for its full name. R is the O···O distance for water/HO₂ and the interplane distance for benzene. The HO₂ geometry is an idealised single hydrogen bond, not the experimental cyclic minimum.</p>
</header>
<script type="application/json" id="eds-data">DATA_JSON</script>
<script>
(()=>{
const data=JSON.parse(document.getElementById('eds-data').textContent);
const select=document.getElementById('eds-system'),slider=document.getElementById('eds-distance'),svg=document.getElementById('eds-inspector');
const NS='http://www.w3.org/2000/svg';
function el(tag,attrs,text){const n=document.createElementNS(NS,tag);Object.entries(attrs).forEach(([k,v])=>n.setAttribute(k,v));if(text!==undefined)n.textContent=text;svg.appendChild(n);return n;}
// Each symbol is [base, subscript, superscript, accessible name].
const edsLabels=[['E','EL','(10)','Electrostatics'],['E','EX','HL','Heitler–London exchange'],
 ['ΔE','DEL','HF','HF delocalisation'],
 ['E','DS','(20)','Direct dispersion'],['ΔE','EX-DEL','(2)','Exchange–delocalisation residual']];
const saptLabels=[['E','elst','(10)','Electrostatics'],['E','exch','(10)','Exchange'],
 [['E','ind,resp','(20)','Response induction'],['E','exch-ind,resp','(20)','Response exchange-induction'],['δ','HF','(2)','Higher-order HF induction correction']],
 ['E','disp','(20)','Direct dispersion'],['E','exch-disp','(20)','Exchange-dispersion']];
function labelName(label){return Array.isArray(label[0])?label.map(x=>x[3]).join(' + '):label[3];}
function symbol(cx,y,label){
 if(Array.isArray(label[0])){label.forEach((part,j)=>{symbol(cx,y+23*j,part);if(j>0)el('text',{x:cx-54,y:y+23*j,'font-size':15,fill:'#213247'},'+');});return;}
 const [base,sub,sup]=label, baseWidth=base==='ΔE'?25:14;
 const start=cx-(baseWidth+Math.max(sub.length,sup.length)*6)/2;
 el('text',{x:start,y,'font-family':'serif','font-style':'italic','font-size':21,fill:'#213247'},base);
 el('text',{x:start+baseWidth,y:y+6,'font-family':'serif','font-size':12,fill:'#213247'},sub);
 el('text',{x:start+baseWidth,y:y-12,'font-family':'serif','font-size':12,fill:'#213247'},sup);
}
function show(){
 const rows=data.filter(x=>x.system===select.value).sort((a,b)=>a.R-b.R);slider.max=rows.length-1;
 const row=rows[Math.min(+slider.value,rows.length-1)];document.getElementById('eds-r').textContent=row.R.toFixed(2)+' Å';slider.setAttribute('aria-valuetext',row.R.toFixed(2)+' ångström');svg.replaceChildren();
 const all=document.getElementById('eds-scale').checked?data.flatMap(r=>[...r.eds,...r.sapt]):[...row.eds,...row.sapt];
 const extent=Math.max(1,...all.map(Math.abs))*1.13,scale=125/extent,y0=178;
 const sets=[{x:60,w:560,values:row.eds,labels:edsLabels,title:'EDS · five sectors (EL12 omitted)'},
             {x:730,w:630,values:row.sapt,labels:saptLabels,title:'SAPT0 · corresponding sectors'}];
 for(const q of sets){el('text',{x:q.x+q.w/2,y:28,'text-anchor':'middle','font-size':19,fill:'#213247'},q.title);
  for(const v of [-extent/2,0,extent/2]){const y=y0-v*scale;el('line',{x1:q.x-6,x2:q.x+q.w+6,y1:y,y2:y,stroke:v===0?'#697889':'#e0e7ef'});el('text',{x:q.x-10,y:y+4,'text-anchor':'end','font-size':12,fill:'#556678'},v.toFixed(1));}
  q.values.forEach((v,i)=>{const step=q.w/q.values.length,x=q.x+i*step+7,h=Math.max(.4,Math.abs(v)*scale);const r=el('rect',{x,y:v>=0?y0-h:y0,width:step-14,height:h,fill:v<0?'#2864a5':'#c84c45',rx:2});const title=document.createElementNS(NS,'title');title.textContent=labelName(q.labels[i])+': '+v.toFixed(6)+' kcal mol⁻¹';r.appendChild(title);symbol(x+(step-14)/2,340,q.labels[i]);el('text',{x:x+(step-14)/2,y:v>=0?y0-h-7:y0+h+17,'text-anchor':'middle','font-size':12,fill:'#213247'},v.toFixed(2));});}
 document.getElementById('eds-numbers').textContent='EDS shown: '+row.eds.reduce((a,b)=>a+b,0).toFixed(5)+' · omitted EL12: '+row.eds_omitted_el12.toFixed(5)+' · CP-MP2 total: '+row.eds_total.toFixed(5)+' kcal mol⁻¹ · SAPT0: '+row.sapt_total.toFixed(5)+' kcal mol⁻¹'+(row.system==='ho2_water'?' · UHF ⟨S²⟩: '+row.s2.toFixed(6):'');
}
document.getElementById('eds-scale').addEventListener('change',show);select.addEventListener('change',show);slider.addEventListener('input',show);show();
})();
</script>
'''.replace('DATA_JSON', json.dumps(simplified, separators=(',', ':')).replace('</', '<\\/'))
    fragment = BeautifulSoup(panel, 'html.parser')
    soup.body.insert(0, fragment)
    footer = BeautifulSoup('<footer class="eds-footer"><a href="https://colab.research.google.com/github/rgora/HVPT-EDS/blob/main/edslib/tutorials/EDS_and_SAPT_distance_scans.ipynb">Open the editable Jupyter notebook</a> · <a href="https://huckel.pl/teaching/">More teaching resources</a></footer>', 'html.parser')
    soup.body.append(footer)
    (output / 'index.html').write_text(str(soup))
    for name in ('EDS_and_SAPT_distance_scans.ipynb', 'eds_sapt_scan.py', 'eds_sapt_reference.json', 'conda-linux-64.lock', 'sapt_dft_scan.py', 'sapt_dft_reference.json', 'stacking_scan.py', 'stacking_reference.json', 'stacking_dft_scan.py', 'stacking_dft_reference.json', 'zoom_plot.py', 'inline_geometry.py', 'README.md'):
        if (HERE / name).exists():
            shutil.copyfile(HERE / name, output / name)
    with zipfile.ZipFile(output / 'eds-sapt-tutorial.zip', 'w', compression=zipfile.ZIP_DEFLATED) as z:
        for name in ('EDS_and_SAPT_distance_scans.ipynb', 'eds_sapt_scan.py', 'eds_sapt_reference.json', 'conda-linux-64.lock', 'sapt_dft_scan.py', 'sapt_dft_reference.json', 'stacking_scan.py', 'stacking_reference.json', 'stacking_dft_scan.py', 'stacking_dft_reference.json', 'zoom_plot.py', 'inline_geometry.py', 'README.md'):
            if (HERE / name).exists():
                z.write(HERE / name, arcname=name)
    print('Rendered', output / 'index.html')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    render(parser.parse_args().output)
