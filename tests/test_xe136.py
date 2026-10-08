import json
from pathlib import Path

import numpy as np


def test_xe136_example_runs_to_completion(tmp_path: Path) -> None:
    """
    Goal:
        Verify that the Xe-136 alpha example completes and writes core outputs.
    Input:
        tmp_path -> pytest temporary output directory.
    Output:
        None.
    """
    repository_root = Path(__file__).resolve().parents[1]
    source_config = repository_root / "examples" / "Xe136_Simko_2018.json"
    config = json.loads(source_config.read_text(encoding="utf-8"))

    config["output_folder"] = str(tmp_path)
    config["debug"] = False

    config_path = tmp_path / "Xe136_Simko_2018.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")

    summary = run(config_path)
    output_directory = tmp_path / config["project_name"]

    assert summary["status"] == "completed"
    assert summary["observables"]["half_life_year"] > 0.0

    for filename in (
        "config.json",
        "energy_list.csv",
        "FnE.csv",
        "phase_space_factors.json",
        "dGamma_dTee.csv",
        "summary.json",
    ):
        assert (output_directory / filename).is_file()

    spectrum = np.atleast_2d(
        np.loadtxt(output_directory / "dGamma_dTee.csv", delimiter=",", skiprows=1)
    )
    assert spectrum.shape[1] == 2
    assert np.all(np.isfinite(spectrum))
    assert np.any(spectrum[:, 1] > 0.0)
