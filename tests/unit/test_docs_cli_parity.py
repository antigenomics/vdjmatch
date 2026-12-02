"""Every registered subcommand must appear in the command-line documentation.

The inventory drifted once already: commands were registered without a
corresponding section, and the documentation named commands as though a reader
could reach them. Neither direction is visible to Sphinx, so it is checked here.
"""
from pathlib import Path

import pytest

from vdjmatch.cli.__main__ import subcommands

DOCS = Path(__file__).resolve().parents[2] / "docs" / "cli.rst"


@pytest.fixture(scope="module")
def documentation():
    # Collapse whitespace: RST wraps a command name across a line break, and a
    # reader still reads one name there.
    return " ".join(DOCS.read_text().split())


def test_every_registered_subcommand_is_documented(documentation):
    registered = subcommands()
    assert registered, "the parser registered no subcommands"
    missing = sorted(name for name in registered
                     if f"vdjmatch {name}" not in documentation and f"``{name}``" not in documentation)
    assert not missing, (
        f"{len(missing)} registered subcommand(s) absent from docs/cli.rst: {', '.join(missing)}. "
        "Add a section, or the inventory under 'Complete subcommand inventory'."
    )


def test_documentation_names_no_unregistered_subcommand(documentation):
    import re

    registered = set(subcommands())
    named = {match.group(1) for match in re.finditer(r"``vdjmatch ([a-z][a-z0-9-]+)", documentation)}
    assert not named - registered, (
        f"docs/cli.rst documents command(s) the parser does not register: {', '.join(sorted(named - registered))}"
    )
