"""Read-only conservative production line inventory and documentation gate."""
import json
import re
from pathlib import Path

root = Path(__file__).resolve().parents[1]
counts = {}
for path in sorted(root.glob("*.mbt")):
    if "test" in path.name or "generated" in path.name:
        continue
    # Excludes blanks, comments, marker lines, tests, examples and generated code.
    counts[path.name] = sum(bool(line.strip()) and not line.lstrip().startswith("//") for line in path.read_text(encoding="utf-8").splitlines())
assert sum(counts.values()) >= 1500, counts
for required in ["README.md", "LICENSE", "docs/architecture.md", "docs/validation.md", "docs/references.md", "docs/competition/duplicate-check.md", "pkg.generated.mbti"]:
    assert (root / required).is_file(), required
text = (root / "README.md").read_text(encoding="utf-8")
interface = (root / "pkg.generated.mbti").read_text(encoding="utf-8")
# Only compare the current release; historical validation totals stay unchanged.
manifest = (root / "moon.mod").read_text(encoding="utf-8")
fields = dict(re.findall(r'(?m)^(name|version|readme) *= *"([^"]+)"$', manifest))
name, version = fields["name"], fields["version"]
release = f"{name}@{version}"
assert fields["readme"] == "README.md"
assert f'package "{name}"' in interface, "module and generated interface disagree"
assert f"`{release}`" in text and f"moon add {release}" in text.splitlines(), release
changelog = (root / "CHANGELOG.md").read_text(encoding="utf-8")
validation = (root / "docs/validation.md").read_text(encoding="utf-8")
assert changelog.split("\n## ", 2)[1].splitlines()[0] == version, "stale CHANGELOG version"
current = validation.split("\n## ", 2)[1]
assert current.startswith(version + "："), "stale validation version"
# Count declarations in the formatted root package, not examples or build files.
tests = sum(len(re.findall(r"(?m)^test +", path.read_text(encoding="utf-8")))
            for path in root.glob("*.mbt"))
assert tests and f"当前源码提供 {tests} 个测试" in text, f"README: expected {tests} tests"
assert f"合计 {tests} 项" in current, f"validation: expected {tests} tests"

assert re.search(r"(?m)^type Spectrum$", interface), "Spectrum must remain opaque"
for accessor in ("axis", "values"):
    assert f"pub fn Spectrum::{accessor}(Self) -> Array[Double]" in interface
for model in ("Pipeline", "Polynomial", "ScatterModel"):
    definition = re.search(rf"(?ms)^pub struct {model} \{{(.*?)^\}}", interface)
    assert definition, f"missing interface for {model}"
    assert "Array[" not in definition.group(1), f"mutable array exposed by {model}"
assert len(re.findall(r"[\u3400-\u9fff]", text)) > 500
for label, path in re.findall(r"\[([^\]]+)\]\(([^)]+)\)", text):
    if not path.startswith(("https://", "http://", "#")):
        assert (root / path.split("#")[0]).is_file(), (label, path)
print(json.dumps({"release": release, "tests": tests, "production_nonblank_noncomment_lines": sum(counts.values()), "files": counts}, indent=2))
