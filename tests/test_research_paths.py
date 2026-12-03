import pytest

from VesselEMPy.research_paths import research_path


def test_roots_are_portable_and_environment_can_override_local_config(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for key in ['PAPER_ROOT', 'SHARED_ROOT', 'ANALYSIS_ROOT', 'RESEARCH_CONFIG']:
        monkeypatch.delenv('VESSELEMPY_' + key, raising=False)
    assert research_path('shared') == tmp_path / 'research-data/shared'
    folder = tmp_path / 'configs'
    folder.mkdir()
    config = folder / 'research.local.yaml'
    config.write_text('shared: ../saved-data\npaper: ../manuscript\n')
    assert research_path('shared') == tmp_path / 'saved-data'
    assert research_path('analysis') == tmp_path / 'saved-data/paper_analysis'
    monkeypatch.setenv('VESSELEMPY_SHARED_ROOT', str(tmp_path / 'override'))
    assert research_path('analysis') == tmp_path / 'override/paper_analysis'
    monkeypatch.setenv('VESSELEMPY_RESEARCH_CONFIG', str(tmp_path / 'missing.yaml'))
    with pytest.raises(FileNotFoundError):
        research_path('paper')
