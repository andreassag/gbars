#!/usr/bin/env python3
import os
import re
import sys
import tomllib

PEP440_RE = re.compile(
    r"""\A
    (?:(?P<epoch>\d+)!)?
    (?P<release>\d+(?:\.\d+)*)
    (?:[._-]?(?P<pre_l>alpha|beta|preview|pre|rc|a|b|c)(?:[._-]?(?P<pre_n>\d+))?)?
    (?:-(?P<post_n1>\d+)|[._-]?(?P<post_l>post|rev|r)(?:[._-]?(?P<post_n2>\d+))?)?
    (?:[._-]?(?P<dev_l>dev)(?:[._-]?(?P<dev_n>\d+))?)?
    (?:\+(?P<local>[a-z0-9]+(?:[._-][a-z0-9]+)*))?
    \Z""",
    re.IGNORECASE | re.VERBOSE,
)
PRE_MAP = {
    "a": "a",
    "alpha": "a",
    "b": "b",
    "beta": "b",
    "c": "rc",
    "pre": "rc",
    "preview": "rc",
    "rc": "rc",
}


def normalize_version(raw: str, label: str) -> str:
    m = PEP440_RE.match(raw)
    if not m:
        sys.exit(f"Invalid version format for {label}: {raw!r}")
    epoch = int(m.group("epoch") or 0)
    release = ".".join(str(int(p)) for p in m.group("release").split("."))
    parts = [f"{epoch}!{release}" if epoch else release]
    if m.group("pre_l"):
        pre_l = PRE_MAP[m.group("pre_l").lower()]
        pre_n = int(m.group("pre_n") or 0)
        parts.append(f"{pre_l}{pre_n}")
    if m.group("post_n1") is not None:
        parts.append(f".post{int(m.group('post_n1'))}")
    elif m.group("post_l"):
        parts.append(f".post{int(m.group('post_n2') or 0)}")
    if m.group("dev_l"):
        parts.append(f".dev{int(m.group('dev_n') or 0)}")
    if m.group("local"):
        local = re.sub(r"[._-]+", ".", m.group("local").lower())
        parts.append(f"+{local}")
    return "".join(parts)


def main() -> None:
    tag_ver = os.environ["GITHUB_REF_NAME"].removeprefix("v")
    with open("Cargo.toml", "rb") as f:
        cargo_ver = tomllib.load(f)["workspace"]["package"]["version"]
    with open("pyproject.toml", "rb") as f:
        py_ver = tomllib.load(f)["project"]["version"]

    norm_tag = normalize_version(tag_ver, "tag")
    norm_cargo = normalize_version(cargo_ver, "Cargo.toml")
    norm_py = normalize_version(py_ver, "pyproject.toml")

    print(
        f"Tag={tag_ver} (norm={norm_tag}) "
        f"Cargo={cargo_ver} (norm={norm_cargo}) "
        f"Py={py_ver} (norm={norm_py})"
    )
    if not (norm_tag == norm_cargo == norm_py):
        sys.exit("Version mismatch after PEP 440 normalization")


if __name__ == "__main__":
    main()
