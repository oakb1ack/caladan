"""Preview managed issue labels with python tools/labels.py. Pass --apply to sync."""

import argparse
import json
import shlex
import subprocess
from pathlib import Path

LABELS = Path(__file__).resolve().parents[1] / ".github/labels.json"


def changes(managed, existing):
    current = {label["name"].casefold(): label for label in existing}
    for name, desired in managed.items():
        old = current.get(name.casefold())
        if old is None:
            command = ["gh", "label", "create", name]
        else:
            command = ["gh", "label", "edit", old["name"]]
            if old["name"] != name:
                command.extend(["--name", name])
            elif (
                old["color"].lower() == desired["color"].lower()
                and old["description"] == desired["description"]
            ):
                continue
        yield command + [
            "--color",
            desired["color"],
            "--description",
            desired["description"],
        ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    managed = json.loads(LABELS.read_text(encoding="utf-8"))
    existing = subprocess.check_output(
        ["gh", "label", "list", "--limit", "1000", "--json", "name,color,description"]
    )
    commands = list(changes(managed, json.loads(existing)))
    if not commands:
        print("Managed labels are up to date.")
    for command in commands:
        print(shlex.join(command), flush=True)
        if args.apply:
            subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
