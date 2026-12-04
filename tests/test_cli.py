from chew import cli as chew_cli


def test_serve_without_dash(cli_runner, monkeypatch):
    monkeypatch.setattr(chew_cli, "have_dash_installed", False)
    result = cli_runner.invoke(chew_cli.cli, ["serve", "cohort.ped", "fingerprint.npz"])
    assert result.exit_code == 1, result.output
    assert "pip install 'ngs-chew[serve]'" in result.output
