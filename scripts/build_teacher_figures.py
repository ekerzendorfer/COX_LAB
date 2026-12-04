#!/usr/bin/env python3
"""Build original, source-based teaching figures for the COX-LAB teacher guide.

No generative imagery; source coordinates are projected, never refitted.
Figure 2 is the unchanged, previously validated chemical teaching drawing.
Use the primary Python runtime with NumPy/Matplotlib/Pillow.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'docs/unterricht/lehrkraefte_v1'
INK = '#173645'
MUTED = '#48616f'
TEAL = '#147c86'
PURPLE = '#8059a6'
GOLD = '#b27b12'
RED = '#ba5651'
RULE = '#c9d6dd'
PALE = '#eef5f7'
COLORS = {'experiment': GOLD, 'run1': RED, 'run2': TEAL, 'af3': PURPLE}
plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':12,
                     'svg.fonttype':'path', 'svg.hashsalt':'cox-teacher-1',
                     'savefig.facecolor':'white', 'axes.unicode_minus':False})


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def page(title, subtitle, height=5.9):
    fig = plt.figure(figsize=(8.5, height), facecolor='white')
    fig.text(.035,.955,title,fontsize=17,weight='bold',color=INK,va='top')
    fig.text(.035,.895,subtitle,fontsize=10.5,color=MUTED,va='top')
    ax = fig.add_axes([.035,.10,.93,.72])
    ax.set_xlim(0,1);ax.set_ylim(0,1);ax.set_axis_off()
    return fig, ax


def box(ax,x,y,w,h,title,body='',color=TEAL,fill=PALE,fontsize=12):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.012,rounding_size=0.015',
                              linewidth=1.2,edgecolor=color,facecolor=fill,clip_on=False))
    if body:
        ax.text(x+w/2,y+h*.73,title,ha='center',va='center',fontsize=fontsize,
                weight='bold',color=color)
        ax.text(x+w/2,y+h*.33,body,ha='center',va='center',fontsize=fontsize-1,
                color=INK,linespacing=1.35)
    else:
        ax.text(x+w/2,y+h/2,title,ha='center',va='center',fontsize=fontsize,
                weight='bold',color=color,linespacing=1.4)


def arrow(ax,a,b,label='',color=MUTED):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=12,
                               linewidth=1.3,color=color,shrinkA=2,shrinkB=3))
    if label:
        ax.text((a[0]+b[0])/2,(a[1]+b[1])/2+.03,label,ha='center',fontsize=9.5,color=MUTED,
                bbox={'facecolor':'white','edgecolor':'none','pad':1.2})


def save(fig,stem):
    fig.savefig(OUT/(stem+'.png'),dpi=280)
    svg_path = OUT/(stem+'.svg')
    fig.savefig(svg_path,metadata={'Date':None})
    # Matplotlib leaves spaces before newlines in SVG paths; normalize only whitespace.
    svg_path.write_text('\n'.join(line.rstrip() for line in svg_path.read_text().splitlines())+'\n')
    plt.close(fig)


def signal_path():
    fig,ax=page('COX: ein gemeinsamer Weg, viele Aufgaben','Vereinfachtes biochemisches Schema; ausgewählte Produkte und Funktionen.',6.5)
    box(ax,.23,.85,.54,.12,'Membranphospholipide','Freisetzung von Arachidonsäure durch Phospholipase A₂',fontsize=11.5)
    box(ax,.02,.56,.27,.15,'Arachidonsäure',color=TEAL)
    box(ax,.365,.56,.27,.15,'PGG₂',color=TEAL)
    box(ax,.71,.56,.27,.15,'PGH₂',color=TEAL)
    arrow(ax,(.29,.635),(.365,.635),'COX')
    arrow(ax,(.635,.635),(.71,.635),'Peroxidase')
    ax.text(.5,.46,'COX-1 und COX-2 besitzen beide Aktivitäten.\nHäm ist für die Katalyse wichtig.',ha='center',va='center',color=INK,fontsize=11)
    for x,label,body in [(.02,'PGE₂','u. a. Schmerzempfindlichkeit,\nFieber; auch Schutzfunktionen'),(.365,'PGI₂ (Prostacyclin)','u. a. Gefäßerweiterung;\nhemmt Plättchenaggregation'),(.71,'TXA₂ (Thromboxan)','u. a. Gefäßverengung;\nfördert Plättchenaggregation')]:
        box(ax,x,.05,.27,.22,label,body,fontsize=11)
    ax.plot([.845,.845],[.55,.34],color=MUTED,lw=1.2)
    ax.plot([.155,.845],[.34,.34],color=MUTED,lw=1.2)
    for x in [.155,.50,.845]:arrow(ax,(x,.34),(x,.28))
    fig.text(.035,.033,'Die nachgeschaltete Enzymausstattung des Gewebes bestimmt mit, welche Produkte entstehen.',fontsize=10,color=MUTED)
    # Explicit feed to arachidonic acid, not directly to the PGG2 intermediate.
    ax.plot([.50,.155],[.80,.80],color=MUTED,lw=1.2)
    ax.plot([.50,.50],[.84,.80],color=MUTED,lw=1.2)
    arrow(ax,(.155,.80),(.155,.72))
    save(fig,'01_cox_signalweg')


def origin_paths():
    fig,ax=page('Zwei Wege zu einem Strukturmodell','Messdaten und KI-Vorhersagen haben unterschiedliche Begründungsgrundlagen.',6.3)
    rows=[(.76,'Protein und Wirkstoff','Aufreinigung, geeignete Probe','Sequenz und Molekülbeschreibung','ggf. Sequenzalignments und Vorlagen'),
          (.53,'Kristall und Röntgenbeugung','Messung von Beugungsintensitäten','Trainiertes KI-Modell','gelernte Muster und chemische Vorgaben'),
          (.30,'Elektronendichte rekonstruieren','einschließlich Phasenbestimmung','Koordinaten vorhersagen','mehrere mögliche Ausgaben'),
          (.07,'Strukturmodell anpassen und prüfen','Abgleich mit experimentellen Daten','Geometrie und Aussage prüfen','Chemie, Kontakte, bekannte Referenz')]
    for y,tl,bl,tr,br in rows:
        box(ax,.01,y,.455,.17,tl,bl,color=GOLD,fontsize=10.8)
        box(ax,.535,y,.455,.17,tr,br,color=PURPLE,fontsize=10.8)
    for x in [.2375,.7625]:
        for y in [.76,.53,.30]:arrow(ax,(x,y-.005),(x,y-.06))
    fig.text(.035,.032,'Beide liefern Modelle. Aktivität, Verträglichkeit und klinischer Nutzen brauchen weitere Untersuchungen.',fontsize=10,color=MUTED)
    save(fig,'03_strukturgewinnung')


def datasets():
    raw=json.loads((ROOT/'data/comparison/v0.4d/comparison.json').read_text())
    values=raw['datasets']
    values.append(json.loads((ROOT/'data/af3/v0.5d/af3.json').read_text())['dataset'])
    for d in values:
        s=d['structure']
        if 'atom_rows' in s:
            atoms=[]
            for row in s['atom_rows']:
                a={**s['atom_defaults'],**dict(zip(s['atom_columns'],row))}
                a['id']=s['atom_id_prefix']+a['source_atom_id'];atoms.append(a)
        else:atoms=s['atoms']
        d['_atoms']={a['id']:a for a in atoms}
        d['_ligand']=next(i for i in d['topology']['instances'] if i['component_id']=='IBP')
    return values


def model_comparison(ds):
    ref=ds[0]['_ligand']; xyz={a['label_atom_id']:np.array(a['xyz']) for a in ref['atoms']}
    normal=np.array([-np.cos(np.deg2rad(50)),0,np.sin(np.deg2rad(50))])
    x=xyz['C5']-xyz['O2'];x-=normal*np.dot(x,normal);x/=np.linalg.norm(x)
    rotation=np.stack([x,np.cross(normal,x),normal]);origin=xyz['O2']
    assert np.isclose(np.linalg.det(rotation),1)
    def proj(a):return (np.array(a['xyz'])-origin)@rotation.T
    fig,axes=plt.subplots(2,2,figsize=(8.5,7.1))
    fig.subplots_adjust(left=.04,right=.98,top=.88,bottom=.15,wspace=.04,hspace=.38)
    titles=['Experiment 4PH9 · S','KI-Lauf 1 · Boltz-2 · R','KI-Lauf 2 · Boltz-2 · S','KI-Lauf 3 · AlphaFold 3 · S']
    fig.text(.035,.96,'Ähnliche Lage genügt nicht: auch die Chemie prüfen',fontsize=16,weight='bold',color=INK,va='top')
    allpoints=[]
    for d in ds:
        allpoints.extend(proj(a)[:2] for a in d['_ligand']['atoms'])
        allpoints.extend(proj(d['_atoms'][c['protein_atom_id']])[:2] for c in d['contacts'])
    allpoints=np.array(allpoints)
    lo=allpoints.min(axis=0)-[1.1,1.3];hi=allpoints.max(axis=0)+[1.1,1.3]
    for ax,d,title in zip(axes.flat,ds,titles):
        ax.set_aspect('equal');ax.set_axis_off();ax.set_xlim(lo[0],hi[0]);ax.set_ylim(lo[1],hi[1])
        ax.set_title(title,fontsize=11.5,weight='bold',color=COLORS[d['id']],pad=7)
        if d['id']!='experiment':
            rp={a['id']:proj(a) for a in ref['atoms']}
            for b in ref['bonds']:
                v=np.array([rp[b['a']],rp[b['b']]])
                ax.plot(v[:,0],v[:,1],color=GOLD,lw=1.0,alpha=.72,zorder=1)
        lig=d['_ligand'];p={a['id']:proj(a) for a in lig['atoms']}
        for b in lig['bonds']:
            v=np.array([p[b['a']],p[b['b']]])
            ax.plot(v[:,0],v[:,1],color=COLORS[d['id']],lw=2,zorder=3)
        for a in lig['atoms']:
            v=p[a['id']];color='#cf484e' if a['element']=='O' else COLORS[d['id']]
            ax.scatter(v[0],v[1],s=30,c=color,edgecolors='white',linewidths=.5,zorder=5)
        for c in d['contacts']:
            a=d['_atoms'][c['protein_atom_id']];v=proj(a);o=p[c['ligand_atom_id']]
            ax.plot([v[0],o[0]],[v[1],o[1]],linestyle=(0,(3,3)),color=MUTED,lw=.8,zorder=1)
            ax.scatter(v[0],v[1],s=33,color='#4c72b0' if a['element']=='N' else '#cf484e',zorder=6)
            off=np.array([-.65,-.8]) if c['id']=='arg120' else np.array([-.65,.65])
            ax.text(v[0]+off[0],v[1]+off[1],c['historical_id'],fontsize=8,color=INK,
                    bbox={'facecolor':'white','edgecolor':'none','pad':1.5})
    fig.text(.035,.092,'Gleiche Projektion der geprüften Koordinaten; dünne goldene Stäbe: Experiment.\nS/R-Befund aus räumlicher Chemieprüfung, nicht aus diesem flachen Bild abgelesen.',fontsize=10,color=MUTED,linespacing=1.5)
    fig.text(.035,.025,'AF3: neutrale IBP-Eingabe und Vorlagen; Boltz: Carboxylat. Keine nachträgliche Ligandenanpassung.',fontsize=9.5,color=MUTED)
    save(fig,'04_modellvergleich')


def contacts(ds):
    fig,ax=plt.subplots(figsize=(8.5,4.7))
    fig.subplots_adjust(left=.20,right=.94,top=.73,bottom=.18)
    fig.text(.035,.96,'Drei ausgewählte Abstände vergleichen',fontsize=17,weight='bold',color=INK,va='top')
    fig.text(.035,.885,'Experiment, Boltz-Lauf 2 und AlphaFold-Modell 0; Werte aus unveränderten Atomkoordinaten.',fontsize=10,color=MUTED)
    rows=['Arg120 · NH2\nzu Ibuprofen-O','Tyr355 · OH\nzu Ibuprofen-O','Häm-Fe\nzu Histidin · NE2']
    for d,off,marker in [(ds[0],.22,'D'),(ds[2],0,'s'),(ds[3],-.22,'o')]:
        values=[c['distance_angstrom'] for c in d['contacts']]+[d['metrics']['Fe_His_auth_A389_NE2_angstrom']]
        for i,v in enumerate(values):
            y=2-i+off
            ax.scatter(v,y,s=56,marker=marker,color=COLORS[d['id']],zorder=5)
            ax.text(v+.08,y,f'{v:.2f}'.replace('.',','),va='center',fontsize=10,color=COLORS[d['id']])
    ax.set_yticks([2,1,0],rows,fontsize=10.5);ax.set_ylim(-.5,2.5)
    ax.set_xlim(0,3.55);ax.set_xlabel('Abstand / Å',fontsize=11)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:g}'.replace('.', ',')))
    ax.grid(axis='x',color=RULE,linewidth=.7);ax.set_axisbelow(True)
    for side in ['top','right','left']:ax.spines[side].set_visible(False)
    handles=[Line2D([],[],marker=m,linestyle='none',color=COLORS[i],label=n,markersize=7) for i,m,n in [('experiment','D','Experiment'),('run2','s','Boltz-Lauf 2'),('af3','o','AlphaFold-Modell 0')]]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.19,.84),ncol=3,frameon=False,fontsize=10)
    fig.text(.035,.03,'Geometrische Einzelwerte: kein Maß für Bindungsenergie, Hemmstärke oder statistische Sicherheit.',fontsize=10,color=MUTED)
    save(fig,'05_kontaktabstaende')


def inhibition():
    fig,ax=plt.subplots(figsize=(8.5,4.5))
    fig.subplots_adjust(left=.19,right=.93,top=.71,bottom=.29)
    fig.text(.035,.96,'Selektivität: eine zusätzliche experimentelle Frage',fontsize=16,weight='bold',color=INK,va='top')
    fig.text(.035,.88,'IC₅₀-Werte aus Warner et al. (1999), Tabelle 1; zwei benannte Assays derselben Studie.',fontsize=10,color=MUTED)
    for i,(label,v1,v2) in enumerate([('Ibuprofen',7.6,20),('Celecoxib',1.2,.34)]):
        y=1-i
        ax.scatter(v1,y+.14,marker='s',s=70,color=TEAL,zorder=5)
        ax.scatter(v2,y-.14,marker='o',s=70,color=PURPLE,zorder=5)
        for value,yy,c in [(v1,y+.14,TEAL),(v2,y-.14,PURPLE)]:
            ax.text(value*1.14,yy,str(value).replace('.',','),va='center',color=c,fontsize=11,weight='bold')
    ax.set_xscale('log');ax.set_xlim(.1,50);ax.set_ylim(-.4,1.4)
    ax.set_yticks([1,0],['Ibuprofen','Celecoxib'],fontsize=11)
    ax.set_xticks([.1,1,10],['0,1','1','10']);ax.set_xlabel('IC₅₀ / µM (logarithmische Skala)',fontsize=11)
    ax.grid(axis='x',which='major',color=RULE);ax.set_axisbelow(True)
    for side in ['top','right','left']:ax.spines[side].set_visible(False)
    handles=[Line2D([],[],marker='s',linestyle='none',color=TEAL,label='COX-1',markersize=7),Line2D([],[],marker='o',linestyle='none',color=PURPLE,label='WHMA-COX-2',markersize=7)]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.18,.82),ncol=2,frameon=False,fontsize=10)
    fig.text(.035,.12,'COX-1: menschliches Vollblut. WHMA-COX-2: A549-Zellen mit zugesetztem menschlichem Blut.\nKleinerer Wert: in diesem Assay weniger Wirkstoff für die halbierte Produktbildung.\nDie Werte stammen nicht aus der 3D-Ansicht und erlauben keine Dosierungsentscheidung.',fontsize=9.5,color=MUTED,linespacing=1.55,va='top')
    save(fig,'06_hemmungsdaten')


def research_path():
    fig,ax=page('Der Forschungsweg im Unterricht','Drei Abschnitte; die AlphaFold-Vertiefung bleibt ein freiwilliger Zusatz.',6.3)
    box(ax,.02,.72,.69,.22,'1  Experiment untersuchen','Orientieren → Bindungstasche → Kontakte messen\nBeobachtung von Erklärung unterscheiden',fontsize=12)
    box(ax,.02,.39,.69,.22,'2  KI-Ergebnisse prüfen','Experiment → Lauf 1 (R) → Lauf 2 (S) → AlphaFold 3\nMolekülform, Lage und Vorgaben vergleichen',fontsize=11.5)
    box(ax,.02,.06,.69,.22,'3  Enzyme und Wirkstoffe vergleichen','COX-1/COX-2 × Ibuprofen/Celecoxib\nStrukturbeobachtung um Hemmungsdaten ergänzen',fontsize=11.5)
    for y in [.72,.39]:arrow(ax,(.365,y-.01),(.365,y-.10))
    box(ax,.79,.41,.19,.18,'Vertiefung','AF3-Details,\nVorlagen, RMSD',color=PURPLE,fontsize=10.5)
    arrow(ax,(.72,.50),(.785,.50),color=PURPLE)
    fig.text(.035,.025,'Durchgehend: vermuten · beobachten · erklären · gegenprüfen · begründet schlussfolgern.',fontsize=10,color=MUTED)
    save(fig,'07_forschungsweg')


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    data=datasets()
    signal_path()
    shutil.copyfile(ROOT/'assets/unterricht/ibuprofen_milieu_v1.png',OUT/'02_ibuprofen_chemie.png')
    shutil.copyfile(ROOT/'assets/unterricht/ibuprofen_milieu_v1.svg',OUT/'02_ibuprofen_chemie.svg')
    origin_paths();model_comparison(data);contacts(data);inhibition();research_path()
    record={
        'version':'1.0','app_version':'0.5e','date':'2026-12-04',
        'generator':'scripts/build_teacher_figures.py','generator_sha256':sha(Path(__file__)),
        'source_hashes':{str(p.relative_to(ROOT)):sha(p) for p in [ROOT/'data/comparison/v0.4d/comparison.json',ROOT/'data/af3/v0.5d/af3.json',ROOT/'assets/unterricht/ibuprofen_milieu_v1.png']},
        'interpretation':{'01':'Original schematic, selected prostanoid functions; no quantitative biology.',
                          '02':'Unchanged chemically validated S-ibuprofen acid/carboxylate figure; no pocket protonation claim.',
                          '03':'Original schematic of distinct experimental and prediction workflows.',
                          '04':'Common orthographic projection of previously aligned atoms; no coordinates modified; no new fit.',
                          '05':'Exact selected same-source heavy-atom distances; no new geometry calculation assumptions.',
                          '06':'Warner et al. 1999 Table 1, COX1 and WHMA-COX2 only, micromolar; logarithmic axis.',
                          '07':'Teaching route, aligned with V0.5e; not an observed learner study.'},
        'af3_notice':'This information is subject to AlphaFold Server Output Terms of Use found at https://alphafoldserver.com/output-terms. Figure 4 is a projection of the rigidly aligned complex; figure 5 uses distances without geometry change.',
        'outputs':{p.name:sha(p) for p in sorted(OUT.glob('*')) if p.suffix in {'.png','.svg'}}
    }
    (OUT/'figures-manifest.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'figures':7,'output':str(OUT)}))


if __name__=='__main__':main()
