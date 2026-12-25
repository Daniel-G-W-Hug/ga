"""The tutorial's program in Python prints what the tutorial shows.

ga_docu/ga_tutorial.pdf prints the C++ program and ga_docu/ga_tutorial_output.txt; the
Python program ga_py/demo/ga_tutorial.py has to print the same lines.
"""
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_the_python_program_prints_the_tutorials_lines(capsys):
    runpy.run_path(str(ROOT / "ga_py" / "demo" / "ga_tutorial.py"))
    expected = (ROOT / "ga_docu" / "ga_tutorial_output.txt").read_text()
    assert capsys.readouterr().out == expected
