"""Regression tests for configuration bounds, path checks and CLI forwarding."""
from pathlib import Path

import pytest
from pydantic import ValidationError
from typer.testing import CliRunner

from plantvirome.cli import app
from plantvirome.config import Config, check_config_paths, load_config
from plantvirome.steps import genbank, satellite


@pytest.mark.parametrize('data', [
    {'hostdeplete': {'min_identity': 80}},
    {'abundance': {'min_breadth': -0.1}},
    {'species': {'species_threshold': 1.01}},
    {'species': {'min_partial_cover': 0.9, 'min_cover': 0.8}},
    {'species': {'species_threshold': 0.95, 'strain_threshold': 0.94}},
    {'satellite': {'groups': {'test': {'reference': 'refs.fa', 'species_threshold': 2}}}},
    {'satellite': {'groups': {'test': {'reference': 'refs.fa', 'min_length': 2000, 'max_length': 1000}}}},
    {'qc': {'min_length': 500, 'max_length': 100}},
    {'rca': {'min_period': 3000, 'max_period': 1000}},
    {'assemble': {'polish_rounds': -1}},
    {'assemble': {'flye_max_bases': -1}},
    {'classify': {'top_pct': 101}},
    {'classify': {'tiers': [[101, 'close']]}},
    {'genbank': {'checkv_max_contamination': 101}},
    {'genbank': {'origin_motif': 'TAATATTAC', 'origin_offset': 9}},
    {'variety': {'min_depth': 0}},
    {'slurm': {'default': {'cpus': 0}}},
    {'slurm': {'steps': {'not_a_step': {}}}},
    {'threads': 0},
    {'qc': {'min_quality': float('nan')}},
])
def test_invalid_config(data):
    with pytest.raises(ValidationError):
        Config.model_validate(data)


def test_defaults_and_valid_boundaries():
    c = Config.model_validate({'assemble': {'polish_rounds': 0, 'flye_max_bases': None},
                               'species': {'species_threshold': 0.91, 'strain_threshold': 0.94},
                               'satellite': {'groups': {'delta': {'reference': 'refs.fa', 'species_threshold': None,
                                                                  'min_length': 500, 'max_length': 1000}}}})
    assert c.assemble.polish_rounds == 0
    assert c.satellite.groups['delta'].species_threshold is None
    assert Config().threads == 4
    assert Config().classify.top_pct == 10


@pytest.mark.parametrize('content', ['[]', 'false', '0', '""'])
def test_non_mapping_yaml_rejected(tmp_path, content):
    path = tmp_path / 'config.yaml'; path.write_text(content)
    with pytest.raises(ValidationError):
        load_config(path)


def test_empty_yaml_is_default(tmp_path):
    path = tmp_path / 'config.yaml'; path.write_text('')
    assert load_config(path) == Config()


def test_paths(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    c = Config.model_validate({'host': {'references': ['host.fa']}, 'databases': {'taxdump': 'tax', 'viral_protein': 'viral.dmnd'}})
    assert len(check_config_paths(c, ['classify'])) == 3
    Path('host.fa').touch(); Path('viral.dmnd').touch(); Path('tax').mkdir()
    assert len(check_config_paths(c, ['classify'])) == 4
    for name in ('nodes.dmp', 'names.dmp', 'merged.dmp', 'delnodes.dmp'):
        (Path('tax') / name).touch()
    assert check_config_paths(c, ['classify']) == []
    assert len(check_config_paths(Config(), ['classify'])) == 2
    assert check_config_paths(Config(), ['qc']) == []


def test_viral_requires_db():
    c = Config.model_validate({'assemble': {'method': 'flye', 'flye_reads': 'viral'}})
    assert any('viral_protein' in e for e in check_config_paths(c, ['assemble']))
    assert check_config_paths(c, ['qc']) == []


def test_validate_cli(tmp_path):
    p = tmp_path / 'config.yaml'; p.write_text('host: {references: [missing.fa]}\n')
    runner = CliRunner()
    assert runner.invoke(app, ['validate-config', str(p)]).exit_code == 0
    r = runner.invoke(app, ['validate-config', str(p), '--check-paths'])
    assert r.exit_code == 1 and 'host.references[0]' in r.output
    assert runner.invoke(app, ['validate-config', str(p), '--steps', 'classify']).exit_code == 1
    assert runner.invoke(app, ['validate-config', str(p), '--steps', 'nope']).exit_code != 0
    p.write_text('species: {species_threshold: 91}\n')
    assert runner.invoke(app, ['validate-config', str(p)]).exit_code == 1


@pytest.mark.parametrize('command', ['genbank', 'run'])
@pytest.mark.parametrize('override', [None, 8])
def test_genbank_threads(tmp_path, monkeypatch, command, override):
    p = tmp_path / 'config.yaml'; p.write_text('threads: 3\n')
    calls = []
    monkeypatch.setattr(genbank, 'run_genbank', lambda cfg, sd, force: calls.append((cfg.threads, force)))
    args = [command, '--config', str(p), '--sample', 's1']
    if command == 'run': args += ['--steps', 'genbank']
    if override is not None: args += ['--threads', str(override)]
    r = CliRunner().invoke(app, args)
    assert r.exit_code == 0, r.output
    assert calls == [(override or 3, False)]


def test_cli_threads_zero(tmp_path):
    p = tmp_path / 'config.yaml'; p.write_text('{}')
    assert CliRunner().invoke(app, ['genbank','--config',str(p),'--sample','s1','--threads','0']).exit_code != 0


def test_satellite_no_threshold_label():
    assert satellite.satellite_call('known_species', False) == 'satellite_related'
    assert satellite.satellite_call('novel_species_candidate', False) == 'satellite_related'
