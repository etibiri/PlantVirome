import json
import subprocess
import sys
import pytest
from typer.testing import CliRunner
from plantvirome.config import Config
from plantvirome.provenance import atomic_json, capture_subprocess, records, run_context, tracked


@pytest.fixture
def cfg():
    return Config(provenance={'record_environment':False})


@tracked('qc')
def fake(cfg,sampledir,reads=None,threads=4,force=False):
    out=sampledir/'qc';out.mkdir(parents=True,exist_ok=True)
    if (out/'.done').exists() and not force:return
    (out/'result.txt').write_text('output')
    capture_subprocess([sys.executable,'-c','pass'],check=True)
    (out/'.done').touch()


def test_effective_threads(tmp_path,cfg):
    fake(cfg,tmp_path/'s',threads=16)
    r=records(tmp_path,'s','qc')[0]
    assert r['effective_configuration']['threads']==16 and r['status']=='success'
    assert r['commands'][0]['returncode']==0 and r['done_marker_present']
    assert r['outputs'][0]['observation']=='new'


def test_cache_preserves_producer(tmp_path,cfg):
    sd=tmp_path/'s';fake(cfg,sd);old=(sd/'qc/provenance.json').read_bytes();fake(cfg,sd,threads=9)
    assert (sd/'qc/provenance.json').read_bytes()==old
    assert {r['status'] for r in records(tmp_path,'s')}=={'success','skipped_cached'}


def test_force_history(tmp_path,cfg):
    sd=tmp_path/'s';fake(cfg,sd);fake(cfg,sd,force=True)
    rows=records(tmp_path,'s');assert len(rows)==2 and len({r['attempt_id'] for r in rows})==2
    assert all(r['status']=='success' for r in rows)


def test_disabled(tmp_path,cfg):
    cfg.provenance.enabled=False;fake(cfg,tmp_path/'s');assert not records(tmp_path,'s')


def test_input_sha(tmp_path,cfg):
    cfg.provenance.fingerprint_mode='sha256';p=tmp_path/'r.fastq';p.write_text('abc')
    fake(cfg,tmp_path/'s',[p]);assert len(records(tmp_path,'s')[0]['inputs'][0]['sha256'])==64


def test_failure(tmp_path,cfg):
    @tracked('qc')
    def fail(cfg,sampledir):
        capture_subprocess([sys.executable,'-c','raise SystemExit(7)'],check=True)
    with pytest.raises(subprocess.CalledProcessError):fail(cfg,tmp_path/'s')
    r=records(tmp_path,'s')[0];assert r['status']=='failed' and r['commands'][0]['returncode']==7
    assert not r['done_marker_present']


def test_run_group(tmp_path,cfg):
    with run_context():fake(cfg,tmp_path/'a');fake(cfg,tmp_path/'b')
    assert records(tmp_path,'a')[0]['run_id']==records(tmp_path,'b')[0]['run_id']


def test_atomic(tmp_path):
    p=tmp_path/'r.json';atomic_json(p,{'a':1});atomic_json(p,{'a':2});assert json.loads(p.read_text())=={'a':2}
    assert list(tmp_path.iterdir())==[p]


def test_no_commands(tmp_path,cfg):
    cfg.provenance.record_commands=False;fake(cfg,tmp_path/'s');assert records(tmp_path,'s')[0]['commands']==[]


def test_unconfigured(tmp_path,cfg):
    @tracked('species')
    def skip(cfg,sampledir):
        out=sampledir/'species';out.mkdir(exist_ok=True);(out/'.done').touch()
    sd=tmp_path/'s';sd.mkdir();skip(cfg,sd);assert records(tmp_path,'s')[0]['status']=='skipped_unconfigured'


def test_cli(tmp_path,cfg):
    from plantvirome.cli import app
    fake(cfg,tmp_path/'s');r=CliRunner().invoke(app,['provenance','--outdir',str(tmp_path),'--sample','s','--json'])
    assert r.exit_code==0 and json.loads(r.output)[0]['status']=='success'


def test_cli_empty(tmp_path):
    from plantvirome.cli import app
    r=CliRunner().invoke(app,['provenance','--outdir',str(tmp_path),'--sample','s','--json'])
    assert r.exit_code==1 and json.loads(r.output)==[]


def test_bad_step(tmp_path):
    with pytest.raises(ValueError):records(tmp_path,'s','bogus')


def test_bad_sample(tmp_path):
    with pytest.raises(ValueError):records(tmp_path,'../s')
