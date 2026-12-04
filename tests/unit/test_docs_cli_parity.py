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


def test_no_document_advertises_a_retired_verb():
    """A verb a cli module still declares, but the parser no longer registers, must not
    be named anywhere a reader is told what they can run.

    1.4.0 retired thirteen command surfaces by deleting their `register` calls and
    leaving the modules, because live code imports functions from them. Four of the
    retired names stayed in the documentation afterwards -- `historical-density`,
    `combine-evidence`, `score-policy` and the `neighbours` alias of `evidence` -- and
    nothing noticed, because the forward check only asks whether a registered command
    is documented. This asks the other question, and over every page rather than
    `cli.rst` alone. `releases.rst` is exempt: it says what past releases shipped, and
    that stays true after a command is retired.
    """
    import ast
    import re

    registered = set(subcommands())
    declared = set()
    for module in sorted((DOCS.parents[1] / "src" / "vdjmatch" / "cli").glob("*.py")):
        for node in ast.walk(ast.parse(module.read_text())):
            if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                    and node.func.attr == "add_parser" and node.args
                    and isinstance(node.args[0], ast.Constant)
                    and isinstance(node.args[0].value, str)):
                declared.add(node.args[0].value)
    retired = declared - registered
    assert retired, "no verb is declared but unregistered; this check has nothing to guard"

    offenders = {}
    for page in sorted(DOCS.parent.glob("*.rst")):
        if page.name == "releases.rst":
            continue
        text = " ".join(page.read_text().split())
        named = {name for name in retired
                 if re.search(rf"``(?:vdjmatch )?{re.escape(name)}(?:``| )", text)}
        if named:
            offenders[page.name] = sorted(named)
    assert not offenders, (
        "documentation names retired command(s) a reader cannot run: "
        + "; ".join(f"{page}: {', '.join(names)}" for page, names in offenders.items())
    )
