#!/usr/bin/env python3
"""Read-only audit of an RNAseq-Risk-Benchmarking checkout. Stdlib only.
Usage: python3 audit_repository.py /path/to/RNAseq-Risk-Benchmarking
"""
import argparse, csv, hashlib, json, re
from pathlib import Path

ap=argparse.ArgumentParser();ap.add_argument('root',type=Path);ap.add_argument('--output',type=Path,default=Path('repository_audit.json'))
a=ap.parse_args();root=a.root.resolve()
if not root.is_dir(): ap.error('Repository directory not found')
readme=root/'README.md'
report={'repository':root.name,'checks':{},'warnings':[]}
def check(name,ok,detail=''):
    report['checks'][name]={'pass':bool(ok),'detail':detail}
check('README exists',readme.is_file())
text=readme.read_text(encoding='utf-8') if readme.is_file() else ''
check('new repository referenced','mtariqi/RNAseq-Risk-Benchmarking' in text)
check('new Zenodo record referenced','25878420' in text)
check('no broken legacy badge syntax',not bool(re.search(r'\[\]\(',text)))
# Inspect local Markdown targets without requiring network access.
links=re.findall(r'(?<!!)\[[^\]]+\]\(([^)]+)\)',text)
images=re.findall(r'!\[[^\]]*\]\(([^)]+)\)',text)
missing=[]
for raw in links+images:
    target=raw.split('#',1)[0].split('?',1)[0]
    if not target or target.startswith(('https://','http://','mailto:','#')):continue
    if not (root/target).exists():missing.append(raw)
check('local README targets exist',not missing,f'{len(missing)} missing')
report['missing_local_targets']=sorted(set(missing))
# Look for both possible risk layouts, never assume one.
risk_dirs=[x for x in [root/'risk-analysis',root] if (x/'scripts'/'07_risk_analysis.R').exists()]
check('risk R script located',bool(risk_dirs),str([str(x.relative_to(root)) for x in risk_dirs]))
if risk_dirs:
    r=risk_dirs[0]
    check('risk audit script located',(r/'scripts'/'audit.R').exists())
    check('risk checksums present',(r/'SHA256SUMS').exists())
    check('risk figures present',(r/'results'/'risk'/'figures.pdf').exists())
    for f in ['summary.csv','primary_heldout.csv','risk_bands.csv']:
        check('risk '+f,(r/'results'/'risk'/f).exists())
    f=r/'results'/'risk'/'primary_heldout.csv'
    if f.exists():
        with f.open(newline='',encoding='utf-8-sig') as h:rows=list(csv.DictReader(h))
        cols=set(rows[0]) if rows else set()
        check('heldout columns',{'dataset','iteration','event','tree','ridge','base'}<=cols,str(sorted(cols)))
        if {'dataset','iteration','event'}<=cols:
            pairs=[(x['dataset'],x['iteration']) for x in rows]
            check('one prediction per dataset/repeat',len(pairs)==len(set(pairs)))
            check('300 datasets',len({x['dataset'] for x in rows})==300)
            check('10 repeats',len({x['iteration'] for x in rows})==10)
            check('22 events per repeat',all(sum(int(x['event']) for x in rows if x['iteration']==rep)==22 for rep in set(x['iteration'] for x in rows)))
        if {'tree','ridge','base'}<=cols:
            try:check('finite probabilities',all(0<=float(x[c])<=1 for x in rows for c in ('tree','ridge','base')))
            except ValueError:check('finite probabilities',False)
    manifest=r/'SHA256SUMS'
    if manifest.exists():
        failures=[];checked=0
        for line in manifest.read_text(errors='replace').splitlines():
            m=re.match(r'^([0-9a-fA-F]{64})\s+\*?(.+)$',line)
            if not m:
                failures.append('malformed manifest entry');continue
            expected,relative=m.groups();f=r/relative
            if not f.resolve().is_relative_to(r.resolve()) or not f.is_file():failures.append('missing '+relative);continue
            actual=hashlib.sha256(f.read_bytes()).hexdigest();checked+=1
            if actual.lower()!=expected.lower():failures.append('hash mismatch '+relative)
        check('checksum manifest verified',checked==39 and not failures,f'{checked} checked, {len(failures)} failures')
        report['checksum_failures']=failures
# Check headings and paths that appear only in runnable code examples.
anchors={re.sub(r'[^a-z0-9 -]','',h.lower()).replace(' ','-') for h in re.findall(r'^#+ (.+)$',text,re.M)}
bad=[x for x in links if x.startswith('#') and x[1:] not in anchors]
check('README heading links',not bad,bad)
figs={f'figures/manuscript/Figure_{i:02}.png' for i in range(1,11)} | {f'figures/manuscript/SF{i}.png' for i in range(1,8)}
check('17 manuscript figures',figs.issubset(images) and all((root/x).is_file() and (root/x).stat().st_size>0 for x in figs))
cmds=re.findall(r'^(?:Rscript|python3|source) (scripts/[A-Za-z0-9_.-]+)',text,re.M)
missing_scripts=[x for x in cmds if not (root/('risk-analysis' if x in ('scripts/07_risk_analysis.R','scripts/audit.R') else '')/x).is_file()]
check('command paths',bool(cmds) and not missing_scripts,missing_scripts)
if risk_dirs:
    from collections import Counter
    def read_csv(path):
        with path.open(encoding='utf-8-sig',newline='') as stream:
            return list(csv.DictReader(stream))
    try:
        diag=read_csv(r/'data/risk/dataset_realism_diagnostics.csv')
        s2={x['dataset']:x for x in diag if x['simulator']=='S2'}
        held=read_csv(r/'results/risk/primary_heldout.csv')
        counts=Counter(x['dataset'] for x in held)
        check('complete repeated predictions',len(held)==3000 and len(s2)==300 and set(counts)==set(s2) and set(counts.values())=={10})
        check('five folds in each repeat',all({int(x['fold']) for x in held if x['iteration']==str(i)}==set(range(1,6)) for i in range(1,11)))
        check('event labels agree with maximum FDP',all(int(x['event'])==(float(s2[x['dataset']]['maximum_FDP'])>.5) for x in held))
        deficient={k for k,v in s2.items() if v['batch_design_full_rank'].upper()=='FALSE'}
        bands=read_csv(r/'results/risk/risk_bands.csv')
        high={x['dataset'] for x in bands if float(x['ridge'])>=.15}
        check('high alerts match 12 rank-deficient designs',len(bands)==300 and len(deficient)==12 and high==deficient)
    except (OSError,KeyError,ValueError,TypeError) as exc:
        check('risk data readable',False,str(exc))
report['passed']=all(x['pass'] for x in report['checks'].values())
report['warnings']=['External DOI metadata and GitHub remote commits cannot be verified offline.','Run risk-analysis/scripts/audit.R separately from the risk-analysis directory to recompute the metrics.','Coauthor approval and journal requirements are outside this script.']
a.output.write_text(json.dumps(report,indent=2),encoding='utf-8')
print('Audit written to',a.output)
for name,v in report['checks'].items():print(('PASS' if v['pass'] else 'CHECK'),name,v['detail'])

if not report['passed']: raise SystemExit(1)
