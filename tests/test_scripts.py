from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_no_carriage_returns_in_scripts_inputs_or_data():
    files = [*ROOT.glob("**/*.sh"), *ROOT.glob("tutorials/*/in.*"), *ROOT.glob("data/*")]
    assert [str(p) for p in files if b"\r" in p.read_bytes()] == []
