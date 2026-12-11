#!/usr/bin/env python3
"""Generate reference pages from Python syntax, without importing PlantVirome."""
import ast
import argparse
from pathlib import Path


def code(node):
    return ast.unparse(node) if node is not None else 'required'


def cell(s):
    return str(s).replace('|', '&#124;').replace('\n', ' ')


def tick(s):
    return '`' + cell(s) + '`'


def generate(root, dest=None):
    src = root / 'src/plantvirome'
    dest = dest or root / 'docs/reference'
    dest.mkdir(parents=True, exist_ok=True)
    cli = ast.parse((src/'cli.py').read_text())
    cfg = ast.parse((src/'config.py').read_text())
    steps = next(ast.literal_eval(n.value) for n in cfg.body if isinstance(n, ast.Assign) and any(isinstance(t,ast.Name) and t.id=='STEPS' for t in n.targets))
    out = ['# Command-line reference', '', 'Generated from `src/plantvirome/cli.py` and `config.py`. The installed CLI help is authoritative for parser behavior.', '', '```bash','plantvirome --help','plantvirome COMMAND --help','```','', 'Global options precede the command. `--version` and `-V` are development features, not available in stable 0.1.2. `version` works in both.', '', 'Canonical step order: ' + ' → '.join(steps)+'.', '', 'Repeated options accept one value per occurrence. Boolean options below show their positive form; inspect `--help` for automatically generated negative forms.', '', 'For `run`, the default step list excludes `diversity`; `submit` includes every canonical step. Explicit `--steps` values are comma-separated without spaces. The scheduler sorts these into canonical order, but does not insert omitted prerequisites.', '', 'The default input when `--reads` is omitted is `<outdir>/<sample>/input/`. `--force` does not invalidate downstream markers. `genbank --threads` overrides YAML threads for CheckV and reference-protein annotation, including when invoked through `run`.', '']
    for node in cli.body:
        if not isinstance(node, ast.FunctionDef): continue
        dec=next((d for d in node.decorator_list if isinstance(d,ast.Call) and isinstance(d.func,ast.Attribute) and isinstance(d.func.value,ast.Name) and d.func.value.id=='app' and d.func.attr in ('command','callback')),None)
        if not dec: continue
        name='Global options' if dec.func.attr=='callback' else (ast.literal_eval(dec.args[0]) if dec.args else node.name.replace('_','-'))
        out += ['## '+name,'',ast.get_docstring(node) or '', '']
        args=node.args.args; defaults=[None]*(len(args)-len(node.args.defaults))+node.args.defaults
        rows=[]
        for a,d in zip(args,defaults):
            if not isinstance(d,ast.Call) or not isinstance(d.func,ast.Attribute): continue
            kind=d.func.attr
            if kind not in ('Option','Argument'): continue
            val=d.args[0] if d.args else None
            default='required' if isinstance(val,ast.Constant) and val.value is Ellipsis else code(val)
            if isinstance(val,ast.Call) and isinstance(val.func,ast.Name) and val.func.id=='Path': default=ast.literal_eval(val.args[0])
            if a.arg=='steps' and name in ('run','submit'): default=', '.join(s for s in steps if name!='run' or s!='diversity')
            if a.arg=='threads' and default=='None': default='YAML threads'
            if a.arg=='sample' and name=='diversity': default='all completed abundance samples'
            aliases=[ast.literal_eval(v) for v in d.args[1:] if isinstance(v,ast.Constant) and isinstance(v.value,str)]
            label=a.arg.upper() if kind=='Argument' else ', '.join(aliases or ['--'+a.arg.replace('_','-')])
            helptext=next((ast.literal_eval(k.value) for k in d.keywords if k.arg=='help' and isinstance(k.value,ast.Constant)), '')
            if not helptext: helptext={'config':'YAML configuration file','outdir':'Output directory','sample':'Sample identifier','threads':'CPU threads','force':'Repeat selected completed step(s)'}.get(a.arg,'')
            rows.append('| '+ ' | '.join([tick(label),tick(code(a.annotation)),tick(default),cell(helptext)])+' |')
        if rows:out += ['| Argument / option | Python type | Default / requirement | Description |','|---|---|---|---|',*rows,'']
        if name!='Global options':out += ['```bash',f'plantvirome {name} --help','```','']
    (dest/'cli.md').write_text('\n'.join(out)+'\n')
    # Extract comments immediately preceding fields, with inline comments if present.
    raw=(src/'config.py').read_text().splitlines()
    classes={n.name:n for n in cfg.body if isinstance(n,ast.ClassDef) and not n.name.startswith('_')}
    def fields(n):return [f for f in n.body if isinstance(f,ast.AnnAssign) and isinstance(f.target,ast.Name)]
    lines=['# YAML parameter reference','','Generated from `src/plantvirome/config.py`. Values are schema defaults, not recommended settings for every dataset.','', 'Unknown fields in model sections are forbidden; `databases`, `metadata`, `groups` and `slurm.steps` are mappings. Numeric bounds and cross-field checks reject invalid thresholds and inverted ranges; optional values may remain null. Cross-field checks include QC lengths, RCA periods, satellite lengths, partial versus full coverage, strain versus species thresholds, motif offsets and Slurm step names. Fractions use 0–1 unless noted; `classify.tiers` uses percentages. Paths are relative to the process working directory, not automatically to the YAML file. `validate-config` checks the schema by default; use `--check-paths` for configured paths and `--steps classify,assemble` to additionally require applicable database keys. File contents and executables are not checked.', '', '`null` disables an optional setting or indicates no value. Model defaults shown as `ClassName()` mean the nested defaults described below.','']
    def table(n):
        result=['| Key | Type | Default | Meaning / constraints |','|---|---|---|---|']
        for f in fields(n):
            comments=[]; i=f.lineno-2
            while i>=0 and raw[i].lstrip().startswith('#'):
                comments.insert(0,raw[i].strip()[1:].strip());i-=1
            inline=raw[f.lineno-1].partition(' #')[2].strip()
            if inline:comments.append(inline)
            if isinstance(f.value,ast.Call) and isinstance(f.value.func,ast.Name) and f.value.func.id=='Field':
                default=code(f.value.args[0]); comments.append('Schema constraints: '+', '.join(k.arg+'='+code(k.value) for k in f.value.keywords))
            else:default=code(f.value)
            result.append('| '+' | '.join([tick(f.target.id),tick(code(f.annotation)),tick(default),cell(' '.join(comments))])+' |')
        return result
    lines += ['## Top-level keys','',*table(classes['Config']),'']
    for f in fields(classes['Config']):
        if isinstance(f.annotation,ast.Name) and f.annotation.id in classes:
            lines += ['## '+f.target.id,'',*table(classes[f.annotation.id]),'']
    lines += ['## satellite.groups entries','',*table(classes['SatelliteGroup']),'','## slurm.default and slurm.steps entries','',*table(classes['Resources']),'', 'Implementation note: `diversity.cluster_min_cover` is evaluated against the longer contig in `diversity.py` (despite an older comment referring to the shorter contig). Coverage can sum overlapping segments. See [Diversity](../pipeline/diversity.md).','']
    (dest/'parameters.md').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('repo',type=Path);a=p.parse_args();generate(a.repo.resolve())
