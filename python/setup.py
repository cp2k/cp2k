from pathlib import Path

from setuptools import setup

# PyPI cannot resolve image paths relative to the CP2K manual.
readme = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
setup(
    long_description=readme.replace(
        "](../_static/",
        "](https://raw.githubusercontent.com/cp2k/cp2k/master/docs/_static/",
    ),
    long_description_content_type="text/markdown",
)
