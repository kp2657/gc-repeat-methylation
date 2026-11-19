import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "guard", Path(__file__).resolve().parents[1] / "tools" / "check_no_person_data.py"
)
guard = importlib.util.module_from_spec(spec)
spec.loader.exec_module(guard)


def test_flags_person_id_column(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("t.tsv").write_text("person_id\tlength\n1\t30\n")
    assert any("person-identifier" in p for p in guard.problems_for("t.tsv"))


def test_allows_aggregate_table(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("agg.tsv").write_text("bin\tn\tmean_meth\n<31\t500\t0.28\n")
    assert guard.problems_for("agg.tsv") == []


def test_flags_forbidden_types_and_dirs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert guard.problems_for("x.bam")
    assert guard.problems_for("results/summary.tsv")
