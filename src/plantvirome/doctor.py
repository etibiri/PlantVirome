"""Non-destructive environment preflight for PlantVirome."""
import importlib.metadata as md
import os
import platform
import re
import shutil
import site
import subprocess
import sys
from pathlib import Path

from . import __version__
from .config import Config, STEPS, check_config_paths

# Reference environment pins, not minimum supported versions.
TOOLS = {
    'chopper': ('0.15.0', '--version'), 'porechop_abi': ('0.5.1', '--version'),
    'minimap2': ('2.31', '--version'), 'TideHunter': ('1.5.6', '-v'),
    'flye': ('2.9.7', '--version'), 'racon': ('1.5.0', '--version'),
    'diamond': ('2.2.9', 'version'), 'taxonkit': ('0.20.0', 'version'),
    'medaka_consensus': (None, '--version'), 'bgzip': (None, '--version'),
    'tabix': (None, '--version'), 'checkv': (None, '--version'), 'sbatch': (None, '--version'),
}

# Version banners that do not print the executable name, e.g. "slurm 22.05.9".
BANNER_NAMES = {'sbatch': 'slurm'}


def required_tools(cfg: Config, steps: list[str], slurm: bool = False) -> set[str]:
    s = set(steps)
    a = cfg.assemble
    tools = set()
    if 'qc' in s:
        tools.add('chopper')
        if cfg.qc.trim_adapters:
            tools.add('porechop_abi')
    if 'hostdeplete' in s and cfg.host.references:
        tools.add('minimap2')
    if 'rca' in s:
        tools.add('TideHunter')
    if 'assemble' in s:
        if a.method == 'units':
            tools.add('minimap2')
        else:
            tools.add('flye')
            if a.flye_collapse_multimers:
                tools.add('TideHunter')
            if a.flye_reads == 'viral':
                tools.add('diamond')
        if a.polish_rounds:
            tools.update(('minimap2', 'racon'))
        if a.polish_medaka_model:
            tools.update(('medaka_consensus', 'bgzip', 'tabix'))
    if 'classify' in s:
        tools.update(('diamond', 'taxonkit'))
    if ('species' in s and cfg.species.reference or
        'satellite' in s and cfg.satellite.groups or
        'variety' in s and cfg.host.variety_references or
        s.intersection(('abundance', 'diversity'))):
        tools.add('minimap2')
    if 'genbank' in s:
        if cfg.genbank.protein_refs:
            tools.add('diamond')
        if cfg.genbank.checkv_db:
            tools.add('checkv')
    if slurm:
        tools.add('sbatch')
    return tools


def probe(name: str, required: bool) -> dict:
    pin, flag = TOOLS[name]
    path = shutil.which(name)
    row = dict(name=name, required=required, path=path, reference_version=pin, version=None)
    if not path:
        return dict(row, status='FAIL' if required else 'OPTIONAL', detail='Not found on PATH')
    try:
        p = subprocess.run([path, flag], capture_output=True, text=True, errors='replace', timeout=8)
        output = (p.stdout + '\n' + p.stderr).strip()
        # Restrict matching to a version-like token on a version/name line or a bare version.
        version = None
        names = '|'.join(map(re.escape, {name, BANNER_NAMES.get(name, name)}))
        for line in output.splitlines():
            if re.search(r'version|'+names+r'|^v?\d+\.\d+', line, re.I):
                m = re.search(r'(?<!\d)v?(\d+\.\d+(?:\.\d+)?)(?!\d)', line)
                if m:
                    version = m.group(1)
                    break
        row['version'] = version
        if p.returncode or not version:
            return dict(row, status='WARN' if required else 'OPTIONAL', detail='Executable found; version probe inconclusive')
        if pin and version != pin:
            return dict(row, status='WARN' if required else 'OPTIONAL', detail='Differs from reference environment pin')
        return dict(row, status='PASS', detail='Executable detected')
    except (OSError, subprocess.TimeoutExpired) as exc:
        return dict(row, status='WARN' if required else 'OPTIONAL', detail=f'Version probe failed: {type(exc).__name__}')


def diagnose(cfg: Config | None = None, steps: list[str] | None = None,
             slurm: bool = False, disk_path: Path = Path('.')) -> dict:
    selected = list(STEPS if steps is None else steps)
    unknown = set(selected) - set(STEPS)
    if unknown:
        raise ValueError(f'Unknown steps: {sorted(unknown)}')
    # General mode checks the pinned baseline, not optional engines.
    effective = cfg if cfg is not None else Config()
    required = required_tools(effective, selected, slurm)
    if cfg is None and steps is None:
        required.update(n for n, (pin, _) in TOOLS.items() if pin)
    checks = []
    def add(name, status, detail):
        checks.append(dict(name=name, status=status, detail=detail))
    add('Python', 'PASS' if sys.version_info >= (3,10) else 'FAIL', platform.python_version())
    try:
        from packaging.requirements import Requirement
        from packaging.version import Version
        reqs = md.requires('plantvirome') or []
        for raw in reqs:
            req = Requirement(raw)
            if req.marker and not req.marker.evaluate({'extra': ''}):
                continue
            try:
                v = md.version(req.name)
                ok = not req.specifier or Version(v) in req.specifier
                add('Python: '+req.name, 'PASS' if ok else 'FAIL', f'{v} (required {req.specifier or "any"})')
            except md.PackageNotFoundError:
                add('Python: '+req.name, 'FAIL', 'Distribution missing')
    except (ImportError, md.PackageNotFoundError) as exc:
        add('Python dependencies', 'WARN', f'Cannot inspect package metadata: {exc}')
    add('User site packages', 'WARN' if site.ENABLE_USER_SITE else 'PASS',
        'Enabled; possible environment shadowing' if site.ENABLE_USER_SITE else 'Disabled')
    if cfg is None:
        add('Configuration paths', 'OPTIONAL', 'No configuration supplied; databases not checked')
    else:
        errors = check_config_paths(cfg, selected)
        if errors:
            for error in errors:
                add('Configuration paths', 'FAIL', error)
        else:
            add('Configuration paths', 'PASS', 'Configured paths and required database keys exist')
    try:
        disk = shutil.disk_usage(disk_path).free
    except OSError as exc:
        disk = None
        add('Disk path', 'WARN', str(exc))
    # Linux reports available physical memory; other platforms may not expose it.
    memory = None
    try:
        for line in Path('/proc/meminfo').read_text().splitlines():
            if line.startswith('MemAvailable:'):
                memory = int(line.split()[1]) * 1024
                break
    except OSError:
        pass
    tools = [probe(n, n in required) for n in TOOLS]
    return dict(schema_version=1, plantvirome_version=__version__, python=sys.version,
                executable=sys.executable, platform=platform.platform(),
                conda_prefix=os.environ.get('CONDA_PREFIX'), steps=selected, slurm=slurm,
                system=dict(cpu_count=os.cpu_count(), available_memory_bytes=memory,
                            disk_free_bytes=disk, disk_path=str(disk_path.resolve())),
                checks=checks, tools=tools)


def exit_code(report: dict, strict: bool = False) -> int:
    statuses = {r['status'] for key in ('checks', 'tools') for r in report[key]}
    return int('FAIL' in statuses or (strict and 'WARN' in statuses))


def render(report: dict) -> str:
    lines = [f"PlantVirome Doctor {report['plantvirome_version']}",
             f"Python: {report['executable']}", f"Platform: {report['platform']}",
             'Steps: '+', '.join(report['steps']), '', 'CHECKS']
    for row in report['checks'] + report['tools']:
        version = f" {row['version']}" if row.get('version') else ''
        path = f" [{row['path']}]" if row.get('path') else ''
        lines.append(f"[{row['status']}] {row['name']}{version}{path}: {row['detail']}")
    lines += ['', 'SYSTEM'] + [f'{k}: {v}' for k,v in report['system'].items()]
    lines.append('Blocking checks failed.' if exit_code(report) else 'No blocking checks failed; this is not a workflow execution test.')
    return '\n'.join(lines)
