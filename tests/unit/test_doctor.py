import json
from unittest.mock import patch
from typer.testing import CliRunner
from plantvirome.cli import app
from plantvirome.config import Config
from plantvirome.doctor import required_tools, probe, diagnose, exit_code


def test_qc_conditional():
    assert required_tools(Config(qc={'trim_adapters': False}), ['qc']) == {'chopper'}
    assert required_tools(Config(), ['qc']) == {'chopper', 'porechop_abi'}


def test_flye_conditional():
    cfg = Config(assemble={'method':'flye','flye_reads':'viral','polish_rounds':0,'flye_collapse_multimers':False})
    assert required_tools(cfg, ['assemble']) == {'flye','diamond'}


def test_optional():
    assert required_tools(Config(), ['species','satellite','variety','genbank','hostdeplete']) == set()
    assert required_tools(Config(), [], True) == {'sbatch'}


def test_medaka():
    cfg = Config(assemble={'polish_medaka_model':'test','polish_rounds':0})
    assert {'medaka_consensus','bgzip','tabix'} <= required_tools(cfg,['assemble'])


def test_missing_executable():
    with patch('plantvirome.doctor.shutil.which', return_value=None):
        assert probe('flye', True)['status'] == 'FAIL'
        assert probe('flye', False)['status'] == 'OPTIONAL'


def test_version_mismatch():
    from subprocess import CompletedProcess
    with patch('plantvirome.doctor.shutil.which', return_value='/fake/flye'), patch('plantvirome.doctor.subprocess.run', return_value=CompletedProcess([],0,'2.9.1','')):
        row = probe('flye',True)
        assert row['status']=='WARN'
        assert row['version']=='2.9.1'


def _probe_output(name, text, code=0):
    from subprocess import CompletedProcess
    with patch('plantvirome.doctor.shutil.which', return_value='/fake/'+name), \
            patch('plantvirome.doctor.subprocess.run', return_value=CompletedProcess([], code, text, '')):
        return probe(name, True)


def test_sbatch_slurm_banner():
    # DEV04-OBS-001: Slurm prints "slurm 22.05.9", without "sbatch" or "version".
    for text, version in (('slurm 22.05.9\n', '22.05.9'), ('slurm-wlm 25.11.2\n', '25.11.2')):
        row = _probe_output('sbatch', text)
        assert (row['status'], row['version']) == ('PASS', version)


def test_slurm_banner_alias_is_sbatch_only():
    assert _probe_output('flye', 'slurm 22.05.9\n')['status'] == 'WARN'
    assert _probe_output('sbatch', 'unexpected output\n')['status'] == 'WARN'
    assert _probe_output('sbatch', 'slurm 22.05.9\n', code=1)['status'] == 'WARN'


def test_exit_codes():
    report={'checks':[{'status':'WARN'}],'tools':[]}
    assert exit_code(report)==0
    assert exit_code(report,True)==1
    report['tools']=[{'status':'FAIL'}]
    assert exit_code(report)==1


def test_cli_invalid_steps():
    result=CliRunner().invoke(app,['doctor','--steps','bogus','--json'])
    assert result.exit_code==2
    assert json.loads(result.stdout)['exit_code']==2


def test_cli_json(tmp_path):
    cfg=tmp_path/'config.yaml'; cfg.write_text('{}')
    with patch('plantvirome.doctor.shutil.which',return_value=None):
        result=CliRunner().invoke(app,['doctor','--config',str(cfg),'--steps','qc','--json'])
    assert result.exit_code==1, result.output
    report=json.loads(result.stdout)
    assert report['exit_code']==1
    assert report['steps']==['qc']
    assert any(r['name']=='chopper' and r['status']=='FAIL' for r in report['tools'])


def test_paths(tmp_path):
    with patch('plantvirome.doctor.shutil.which',return_value=None):
        report=diagnose(Config(),['classify'],disk_path=tmp_path)
    assert any('databases.viral_protein' in r['detail'] and r['status']=='FAIL' for r in report['checks'])
