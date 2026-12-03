"""Record the verified environment without changing any installed packages."""

from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    check = json.loads((root / "reports/environment-check.json").read_text(encoding="utf-8"))
    if check["status"] != "passed" or check["executable"] != sys.executable:
        raise RuntimeError("Run the environment check with this interpreter first")
    target = root / "environments"
    frozen = subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True)
    (target / "requirements-win-64.lock.txt").write_text(
        "# Full pip snapshot, verified on Windows x86-64 / Python 3.12.\n"
        "--index-url https://pypi.org/simple\n"
        "--extra-index-url https://download.pytorch.org/whl/cpu\n" + frozen,
        encoding="utf-8",
    )
    direct = list(check["versions"])
    lines = ["# Direct requirements pinned after successful local CPU checks.",
             "name: perturbgraph-cpu", "channels:", "  - https://repo.anaconda.com/pkgs/main",
             "  - nodefaults", "dependencies:", f"  - python={platform.python_version()}",
             f"  - pip={version('pip')}", "  - pip:",
             "      - --index-url https://pypi.org/simple",
             "      - --extra-index-url https://download.pytorch.org/whl/cpu"]
    lines.extend(f"      - {name}=={version(name)}" for name in direct)
    (target / "environment.yml").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (target / "versions.json").write_text(json.dumps({
        "python": platform.python_version(), "pip": version("pip"),
        "verified_platform": "win-64", "packages": check["versions"],
        "linux_tested": False,
    }, indent=2) + "\n", encoding="utf-8")
    print("Wrote environment.yml, requirements-win-64.lock.txt and versions.json")


if __name__ == "__main__":
    main()
