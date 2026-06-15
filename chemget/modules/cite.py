"""Generate citations for chemget dependencies."""

from __future__ import annotations

import typer

CITATIONS = {
    "rdkit": {
        "text": "RDKit: Open-Source Cheminformatics Software. https://www.rdkit.org/",
        "bibtex": """@misc{rdkit2024,
  title = {{RDKit}: Open-Source Cheminformatics Software},
  howpublished = {https://www.rdkit.org/},
  year = {2024},
}""",
    },
    "chembl": {
        "text": "ChEMBL: A large-scale bioactivity database for drug discovery. Nucleic Acids Research, 2012.",
        "bibtex": """@article{chembl2012,
  author = {Gaulton, A. and others},
  title = {{ChEMBL}: A large-scale bioactivity database for drug discovery},
  journal = {Nucleic Acids Research},
  year = {2012},
  volume = {40},
  pages = {D1100-D1107},
}""",
    },
    "pubchem": {
        "text": "PubChem: A public chemical database. Nucleic Acids Research, 2019.",
        "bibtex": """@article{pubchem2019,
  author = {Kim, S. and others},
  title = {{PubChem} 2019 update: improved access to chemical data},
  journal = {Nucleic Acids Research},
  year = {2019},
  volume = {47},
  pages = {D1102-D1109},
}""",
    },
    "scikit-learn": {
        "text": "Pedregosa et al., Scikit-learn: Machine Learning in Python. JMLR 12, 2011.",
        "bibtex": """@article{sklearn2011,
  author = {Pedregosa, F. and others},
  title = {Scikit-learn: Machine Learning in {Python}},
  journal = {Journal of Machine Learning Research},
  year = {2011},
  volume = {12},
  pages = {2825-2830},
}""",
    },
    "numpy": {
        "text": "Harris et al., Array programming with NumPy. Nature 585, 2020.",
        "bibtex": """@article{numpy2020,
  author = {Harris, C.R. and others},
  title = {Array programming with {NumPy}},
  journal = {Nature},
  year = {2020},
  volume = {585},
  pages = {357-362},
}""",
    },
    "pandas": {
        "text": "pandas: Python Data Analysis Library. https://pandas.pydata.org/",
        "bibtex": """@misc{pandas2024,
  title = {pandas: Python Data Analysis Library},
  howpublished = {https://pandas.pydata.org/},
  year = {2024},
}""",
    },
    "cdi": {
        "text": "ChemicalDice: Molecular embedding for drug discovery. https://github.com/whitead/chemical-dice",
        "bibtex": """@software{chemicaldice,
  author = {White, A.D.},
  title = {{ChemicalDice}: Molecular embedding for drug discovery},
  howpublished = {https://github.com/whitead/chemical-dice},
}""",
    },
    "chemget": {
        "text": "ChemGet: A gget-inspired CLI and Python toolkit for cheminformatics. https://github.com/chemget/chemget",
        "bibtex": """@software{chemget2025,
  author = {ChemGet Contributors},
  title = {{ChemGet}: A gget-inspired CLI and Python toolkit for cheminformatics},
  year = {2025},
}""",
    },
}


def cite(
    packages: list[str],
    output: str | None = None,
    bibtex: bool = False,
) -> str:
    """Generate citations for packages used.

    Parameters
    ----------
    packages : list of str
        Package names (``rdkit``, ``chembl``, ``pubchem``, ``cdi``, etc.).
    output : str or None
        Output file.
    bibtex : bool
        Output BibTeX instead of plain text.

    Returns
    -------
    str
        Citation text.
    """
    lines = []
    for pkg in packages:
        pkg_lower = pkg.lower()
        if pkg_lower in CITATIONS:
            if bibtex:
                lines.append(CITATIONS[pkg_lower]["bibtex"])
            else:
                lines.append(CITATIONS[pkg_lower]["text"])
        else:
            lines.append(f"[{pkg}] No citation available.")

    result = "\n\n".join(lines)

    if output:
        with open(output, "w") as f:
            f.write(result)
        import logging
        logging.getLogger("chemget").info(f"Citations written to {output}")

    return result


# ── CLI registration ─────────────────────────────────────────────────────────

def register(app: typer.Typer) -> None:
    @app.command(name="cite")
    def _cli_cite(
        packages: list[str] = typer.Argument(
            ..., help="Package names to cite (rdkit, chembl, pubchem, etc.)"
        ),
        output: str | None = typer.Option(None, "--output", "-o", help="Output file"),
        bibtex: bool = typer.Option(False, "--bibtex", "-b", help="Output BibTeX format"),
    ):
        """Generate citations for packages used."""
        result = cite(packages=packages, output=output, bibtex=bibtex)
        if output is None:
            typer.echo(result)
