"""Every Python example in the README and the docs runs as written, and the README shows the demo as it prints."""
import re
from pathlib import Path

import pytest

import certiflow_ue as cf

ROOT = Path(__file__).resolve().parents[1]
DOCUMENTS = [ROOT / "README.md", *sorted((ROOT / "docs").glob("*.md"))]


@pytest.mark.parametrize("document", DOCUMENTS, ids=lambda path: path.name)
def test_python_examples_run(document, files, monkeypatch):
    monkeypatch.chdir(files)
    namespace = {"__name__": "__docs__"}
    for block in re.findall(r"```python\n(.*?)```", document.read_text(encoding="utf-8"), flags=re.S):
        exec(compile(block, str(document), "exec"), namespace)


def test_readme_shows_the_demo_output(capsys):
    cf.demo()
    shown = re.search(r"```text\n(CertiFlow demo.*?)```", (ROOT / "README.md").read_text(encoding="utf-8"), flags=re.S)
    assert shown and capsys.readouterr().out.split() == shown.group(1).split()
