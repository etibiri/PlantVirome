"""Per-step provenance, independent of cache validity and scientific algorithms."""
import contextvars
import functools
import inspect
import json
import logging
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

from . import __version__
from .fingerprint import canonical_digest, fingerprint, inventory

_ACTIVE = contextvars.ContextVar('plantvirome_provenance', default=None)
_RUN = contextvars.ContextVar('plantvirome_run_id', default=None)
LOG = logging.getLogger(__name__)


def now():
    return datetime.now(timezone.utc).isoformat()


@contextmanager
def run_context():
    token = _RUN.set(uuid.uuid4().hex)
    try:
        yield
    finally:
        _RUN.reset(token)


def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=path.parent,
                                         prefix='.prov-', delete=False) as f:
            tmp = Path(f.name)
            json.dump(data, f, indent=2, ensure_ascii=False, allow_nan=False)
            f.write('\n')
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)


def source_revision():
    # Only inspect an editable checkout containing this exact module, not cwd.
    root = Path(__file__).resolve().parents[2]
    if not (root / '.git').exists():
        return None
    try:
        p = subprocess.run(['git','-C',str(root),'rev-parse','HEAD'], capture_output=True, text=True, timeout=5, check=True)
        dirty = subprocess.run(['git','-C',str(root),'status','--porcelain'], capture_output=True, text=True, timeout=5, check=True)
        return {'commit': p.stdout.strip(), 'dirty': bool(dirty.stdout.strip())}
    except (OSError, subprocess.SubprocessError):
        return None


def environment():
    import importlib.metadata as md
    versions = {}
    for n in ('typer','pydantic','pyyaml','numpy','scipy','pyrodigal-gv'):
        try:
            versions[n] = md.version(n)
        except md.PackageNotFoundError:
            versions[n] = None
    return {'python': sys.version, 'python_executable': sys.executable,
            'platform': platform.platform(), 'dependencies': versions,
            'slurm': {k: os.environ[k] for k in ('SLURM_JOB_ID','SLURM_CPUS_PER_TASK','SLURM_ARRAY_TASK_ID') if k in os.environ}}


def capture_subprocess(cmd, **kwargs):
    """Pass through subprocess.run while recording only argv, not stdin/env/output."""
    rec = _ACTIVE.get()
    if rec is None:
        return subprocess.run(cmd, **kwargs)
    argv = [str(x) for x in cmd]
    row = {'argv': argv, 'cwd': str(Path(kwargs.get('cwd') or '.').absolute()),
           'executable': shutil.which(argv[0]), 'started_at': now()}
    start = time.monotonic()
    rec['commands'].append(row)
    try:
        result = subprocess.run(cmd, **kwargs)
        row['returncode'] = result.returncode
        return result
    except BaseException as exc:
        row['error_type'] = type(exc).__name__
        if isinstance(exc, subprocess.CalledProcessError):
            row['returncode'] = exc.returncode
        raise
    finally:
        row.update(finished_at=now(), duration_seconds=time.monotonic()-start)
        name = Path(argv[0]).name
        if rec.get('environment') is not None and name not in rec['tool_versions']:
            try:
                from .doctor import TOOLS, probe
                if name in TOOLS:
                    rec['tool_versions'][name] = probe(name, True)
                else:
                    rec['tool_versions'][name] = {'path': row['executable'], 'version': None}
            except Exception as exc:
                rec['tool_versions'][name] = {'error_type': type(exc).__name__}


def resources(step, cfg, args):
    """Declared candidate dependencies, not a file-access trace."""
    sd = args.get('sampledir')
    inputs, databases = [], []
    def files(*names):
        inputs.extend(sd / n for n in names)
    def db(*names):
        databases.extend(cfg.databases[n] for n in names if n in cfg.databases)
    if step == 'qc':
        for p in args.get('reads') or [sd/'input']:
            p = Path(p)
            inputs.extend(sorted(f for f in p.iterdir() if '.fastq' in f.name or '.fq' in f.name) if p.is_dir() else [p])
    elif step == 'hostdeplete':
        files('qc/reads.qc.fastq.gz'); databases.extend(cfg.host.references)
    elif step == 'rca':
        files('hostdeplete/reads.nonhost.fastq.gz')
    elif step == 'assemble':
        a = cfg.assemble
        if a.method == 'units':
            files('rca/units.fasta')
        else:
            files({'nonhost':'hostdeplete/reads.nonhost.fastq.gz','qc':'qc/reads.qc.fastq.gz','raw':'qc/raw.fastq.gz','viral':'qc/reads.qc.fastq.gz'}[a.flye_reads])
            if a.flye_reads == 'viral': db('viral_protein')
        if a.polish_rounds or a.polish_medaka_model: files('hostdeplete/reads.nonhost.fastq.gz')
    elif step == 'classify':
        files('assemble/contigs.fasta'); db('viral_protein','taxdump')
    elif step == 'species':
        if cfg.species.reference:
            files('assemble/contigs.fasta'); databases.append(cfg.species.reference)
    elif step == 'satellite':
        if cfg.satellite.groups:
            files('assemble/contigs.fasta','classify/taxonomy.tsv'); databases.extend(g.reference for g in cfg.satellite.groups.values())
    elif step == 'abundance':
        files('assemble/contigs.fasta','hostdeplete/reads.nonhost.fastq.gz')
    elif step == 'variety':
        if cfg.host.variety_references:
            files('qc/reads.qc.fastq.gz'); databases.extend(cfg.host.variety_references)
    elif step == 'genbank':
        files('assemble/contigs.fasta','assemble/contigs.tsv','classify/taxonomy.tsv','abundance/abundance.tsv','species/species.tsv','satellite/satellites.tsv','../cohort/diversity/contamination.tsv')
        databases.extend(p for p in (cfg.genbank.checkv_db,cfg.genbank.protein_refs,cfg.genbank.metadata_csv) if p is not None)
    elif step == 'diversity':
        root = args['outdir']
        samples = args.get('samples') or sorted(p.parent.parent.name for p in root.glob('*/abundance/.done'))
        for s in samples:
            inputs.extend(root/s/n for n in ('assemble/contigs.fasta','abundance/abundance.tsv','classify/taxonomy.tsv'))
            if cfg.diversity.exclude_unclassified:
                inputs.extend(root/s/n for n in ('species/species.tsv','satellite/satellites.tsv'))
    return inputs, databases


def snapshot(paths, mode):
    return [row for p in dict.fromkeys(paths) for row in inventory(p, mode)]


def output_files(out):
    """Return retained scientific files, excluding execution metadata."""

    out = Path(out)

    if not out.is_dir():
        return []

    excluded_names = {
        ".provenance",
        ".done",
        ".species-inputs.json",
        "provenance.json",
        ".cache.json",
        ".cache.lock",
        ".execution.lock",
        ".quarantine",
    }

    excluded_prefixes = (
        ".prov-",
        ".cache-tmp-",
        ".done-tmp-",
    )

    return sorted(
        p for p in out.rglob("*")
        if p.is_file()
        and not any(
            part in excluded_names
            or part.startswith(excluded_prefixes)
            for part in p.relative_to(out).parts
        )
    )


def tracked(step):
    """Instrument actual step entry points, including Python API and Slurm CLI."""
    def decorate(fn):
        sig = inspect.signature(fn)
        @functools.wraps(fn)
        def wrapped(*a, **kw):
            bound = sig.bind(*a, **kw); bound.apply_defaults()
            args = bound.arguments; cfg = args['cfg']; opt = cfg.provenance
            if not opt.enabled:
                return fn(*a, **kw)
            out = args['outdir']/'cohort'/'diversity' if step == 'diversity' else args['sampledir']/step
            mode = opt.fingerprint_mode
            attempt = uuid.uuid4().hex
            rec = {'schema_version': 1, 'run_id': _RUN.get() or attempt, 'attempt_id': attempt,
                   'step': step, 'sample_id': None if step == 'diversity' else args['sampledir'].name,
                   'samples_requested': args.get('samples'), 'plantvirome_version': __version__,
                   'source_revision': source_revision(), 'started_at': now(), 'status': 'running',
                   'force': args.get('force',False), 'cwd': str(Path.cwd()),
                   'input_semantics': 'declared candidate dependencies, not observed file accesses',
                   'commands': [], 'tool_versions': {}, 'fingerprint_mode': mode,
                   'environment': environment() if opt.record_environment else None,
                   'warnings': []}
            if step in ("diversity", "genbank"):
                from .consumer_state import current_snapshot
                rec["species_inputs"] = current_snapshot()
            effective = cfg.model_dump(mode='json')
            effective['threads'] = args.get('threads',cfg.threads)
            rec['effective_configuration'] = effective
            rec['configuration_sha256'] = canonical_digest(effective)
            path = out/'.provenance'/f'{attempt}.json'
            cached = (out/'.done').exists() and not args.get('force',False)
            skip_cfg = (step == 'species' and not cfg.species.reference or step == 'satellite' and not cfg.satellite.groups or step == 'variety' and not cfg.host.variety_references)
            start = time.monotonic()
            before = {}
            try:
                if not cached and not skip_cfg:
                    if step == 'diversity':
                        rec['samples_selected'] = args.get('samples') or sorted(p.parent.parent.name for p in args['outdir'].glob('*/abundance/.done'))
                    inputs, databases = resources(step,cfg,args)
                    if opt.record_inputs: rec['inputs'] = snapshot(inputs,mode)
                    if opt.record_databases: rec['databases'] = snapshot(databases,mode)
                    if opt.record_outputs: before = {str(p.absolute()): fingerprint(p,'fast') for p in output_files(out)}
            except Exception as exc:
                rec['warnings'].append('Pre-execution inventory incomplete: '+type(exc).__name__)
            # A failure to persist provenance must not silently produce a supposedly tracked run.
            atomic_json(path,rec)
            token = _ACTIVE.set(rec if opt.record_commands else None)
            try:
                result = fn(*a, **kw)
                rec['status'] = 'skipped_cached' if cached else 'skipped_unconfigured' if skip_cfg else 'success'
                return result
            except BaseException as exc:
                rec['status'] = 'failed'
                rec['error'] = {'type': type(exc).__name__, 'message': str(exc)[:2000]}
                raise
            finally:
                _ACTIVE.reset(token)
                rec.update(finished_at=now(),duration_seconds=time.monotonic()-start,
                           done_marker_present=(out/'.done').exists())
                try:
                    if opt.record_outputs and not cached and not skip_cfg:
                        rec['outputs'] = []
                        for p in output_files(out):
                            fast = fingerprint(p,'fast')
                            old = before.get(str(p.absolute()))
                            row = fingerprint(p,mode) if mode != 'fast' else fast
                            row['observation'] = 'new' if old is None else 'unchanged_metadata' if old == fast else 'changed_metadata'
                            rec['outputs'].append(row)
                    atomic_json(path,rec)
                    # Never overwrite the last producing record on a cache hit.
                    if not cached and rec['status'] == 'success':
                        atomic_json(out/'provenance.json',rec)
                except Exception as exc:
                    LOG.warning('Cannot finalize provenance %s: %s',path,exc)
                    # Preserve original biological error; successful computation with
                    # failed provenance is explicit, not silently marked as validated.
                    if rec['status'] != 'failed':
                        raise
        return wrapped
    return decorate


def records(root, sample=None, step=None):
    from .config import STEPS
    root = Path(root)
    if step is not None and step not in STEPS:
        raise ValueError('Unknown step: '+step)
    if sample is not None and (Path(sample).name != sample or sample in ('.','..','')):
        raise ValueError('Sample must be a single directory name')
    base = root/(sample or 'cohort')
    paths = sorted(base.glob(f'{step or "*"}/.provenance/*.json'))
    return sorted((json.loads(p.read_text()) for p in paths), key=lambda r: (r['started_at'], r['attempt_id']))
