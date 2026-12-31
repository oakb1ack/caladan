# Contributing to Caladan

Search [issues](https://github.com/oakb1ack/caladan/issues) and [pull requests](https://github.com/oakb1ack/caladan/pulls) first. Report a wrong result with the smallest structure that reproduces it, the versions, the result and the source of the expected value. Discuss a new solver, convention or breaking change in an issue before writing it.

## Set up

```sh
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\Activate.ps1
python -m pip install -e . -r tools/requirements.txt
```

[Report a slowdown](benchmarks/cost/README.md#report-a-slowdown).

## Prepare a change

```sh
python tools/check.py --fix
python tools/test.py
```

- Solve one problem per pull request, from the latest `main`.
- Test through the public interface. A test for a fix must fail without it.
- Check a numerical change against an independent reference. Show convergence with grid and cutoff.
- Reserve comments for `# Why:` constraints and `# Reference:` sources.
- If a program can detect a mistake, add a rule to `tools/lint.py`.
- Read the full diff. You are responsible for generated code.

Merge after **PR checks** pass.

## Write documentation

| Text | Home | Word limit |
|---|---|---:|
| Purpose, installation, first example, main limitation | README | 500 |
| Inputs, units, results, errors, assumptions | Docstring | |
| How to do a task | Script in `examples/` | |
| Agreement with a reference | README of that benchmark | 400, RCWA 900 |
| Change that users notice | Changelog | 20 |
| Traps for coding agents | `AGENTS.md` | 500 |
| Investigation history, derivations | Pull request or issue | |

A benchmark page has one sentence on what it compares, the command, one main table and up to five caveats. State every disagreement, unconverged result and validity limit with its size and known cause.

- State each fact once. Extend a page before adding one.
- Add a function to the README only if every new user needs it.
- Repeat recorded numbers only to support a conclusion.
- Use a neutral tone and the active voice, with one idea per sentence.
- Describe current behavior and leave out project history.
- Use one name and unit for each quantity.
- Support claims about accuracy or speed with a number or link.
- Use bold for warnings only.

The [unslop skill](https://github.com/cursor/plugins/blob/main/pstack/skills/unslop/SKILL.md) is the style reference. Physics terms such as substrate keep their literal meaning.

## Update GitHub Actions

Pin each action to its release's full commit SHA. Check with `go run github.com/rhysd/actionlint/cmd/actionlint@v1.7.12 -shellcheck=`. For `release.yml`, review permissions, environments and artifact handoffs. Never publish to test an update.

## Release

1. In a pull request, set the version in `pyproject.toml` and `CITATION.cff`, the citation date, and a dated changelog heading below an empty Unreleased.
2. With Python 3.11 or later and PyYAML, run `python tools/check_release.py v0.1.0` with the new tag.
3. After merging, push the tag and run `gh workflow run release.yml --ref v0.1.0`.
4. Check the TestPyPI result, then approve PyPI.
5. Publish the GitHub release to archive it on Zenodo, and link the version DOI.
