import json

from gcrep.manifest import sha256_file, write_manifest


def test_sha256_known_value(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("abc")
    assert sha256_file(f) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def test_manifest_records_params_and_inputs(tmp_path):
    f = tmp_path / "in.txt"
    f.write_text("abc")
    out = tmp_path / "run" / "manifest.json"
    m = write_manifest(out, "stage0", {"min_gc_fraction": 0.7}, [f], repo=tmp_path)
    loaded = json.loads(out.read_text())
    assert loaded["stage"] == "stage0"
    assert loaded["params"] == {"min_gc_fraction": 0.7}
    assert loaded["inputs"][str(f)] == m["inputs"][str(f)]
    assert loaded["git"]["commit"] is None  # tmp dir is not a git repo
