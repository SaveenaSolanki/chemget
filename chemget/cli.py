"""Command-line interface for chemget.

Usage::

    chemget search aspirin
    chemget info aspirin
    chemget resolve aspirin --to smiles inchikey pubchem chembl
    chemget validate molecules.smi
    chemget canonical molecules.smi
    chemget standardize molecules.smi --remove-salts --largest-fragment
    chemget descriptors molecules.smi --type rdkit
    chemget fingerprint molecules.smi --type ecfp6
    chemget scaffold molecules.smi
    chemget similar aspirin --against library.smi --top 5
    chemget audit molecules.smi
    chemget ...
"""

from __future__ import annotations

import typer
from rich.console import Console

import chemget
from chemget.modules import register_commands

# ── Main app ─────────────────────────────────────────────────────────────────

app = typer.Typer(
    name="chemget",
    help="A gget-inspired CLI and Python toolkit for cheminformatics.",
    rich_markup_mode="rich",
    no_args_is_help=True,
    add_completion=False,
)

console = Console()


# ── Version ──────────────────────────────────────────────────────────────────

def _version_callback(value: bool) -> None:
    if value:
        console.print(f"chemget version [bold]{chemget.__version__}[/bold]")
        raise typer.Exit()


@app.callback()
def main(
    ctx: typer.Context,
    version: bool | None = typer.Option(
        None, "--version", "-V",
        help="Show version and exit.",
        callback=_version_callback,
        is_eager=True,
    ),
    quiet: bool = typer.Option(
        False, "--quiet", "-q",
        help="Suppress progress bars and info messages.",
    ),
):
    """chemget — A gget-inspired toolkit for cheminformatics."""
    if quiet:
        import logging
        logging.getLogger("chemget").setLevel(logging.WARNING)
    ctx.params["quiet"] = quiet


# ── Register all module commands ────────────────────────────────────────────

register_commands(app)


# ── Entry point ─────────────────────────────────────────────────────────────

def entry() -> None:
    """Console entry point."""
    app()


if __name__ == "__main__":
    entry()
