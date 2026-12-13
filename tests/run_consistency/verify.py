"""Compare two complete annotation directories or two post-run CLI replays."""
import argparse
import hashlib
import json
from pathlib import Path


def check_manifest(root, manifest):
    for name, record in manifest["outputs"].items():
        path = root / name
        data = path.read_bytes()
        if (record["size"] != len(data) or record["sha256"] != hashlib.sha256(data).hexdigest()
                or Path(record["path"]) != path.resolve()):
            raise ValueError(f"Invalid file record for {path}")
        # Compare the actual files separately, including the complete HTML payloads.
        if name.endswith((".html", ".json")):
            del record["sha256"], record["size"]


def normalized(path, root, source, rule_sources):
    """Retain the full viewer template and payload except run-specific metadata."""
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".html":
        prefix, payload = text.split('<script id="kolach-data" type="application/json">', 1)
        payload, suffix = payload.split("</script>", 1)
        data = json.loads(payload)
        for key in ("created", "input_dir", "kolach_version"):
            del data["meta"][key]
        # An archived checkout has another absolute resource path. Check
        # both the relative filename and contents before normalizing its root.
        rule_file = Path(data["pathways"]["rules_source"])
        if rule_file in rule_sources:
            data["pathways"]["rules_source"] = hashlib.sha256(rule_file.read_bytes()).hexdigest()
        return prefix, json.dumps(data, sort_keys=True), suffix

    data = json.loads(text)
    if path.name == "kolach_run.json":
        check_manifest(root, data)
        del data["created"], data["kolach_version"]
    elif path.name == "kolach_compare_metadata.json":
        del data["kolach_version"]
    text = json.dumps(data, sort_keys=True)
    return text.replace(str(source.resolve()), "<src>").replace(str(root.resolve()), "<run>")


def files(root, post):
    targets = [root]
    if not post and not (root / "kolach_run.json").is_file():
        raise FileNotFoundError(root / "kolach_run.json")
    if post:
        targets = [root / name for name in ("exports", "exports_quiet", "specialise_rerun",
                                             "genome_plot_rerun.html", "report_rerun.html", "quiet.stderr.log")]
        if (root / "compare").is_dir():
            targets.append(root / "compare")
    result = set()
    for target in targets:
        if not target.exists():
            raise FileNotFoundError(target)
        for path in [target] if target.is_file() else target.rglob("*"):
            if path.is_file():
                result.add(path.relative_to(root))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--post", action="store_true")
    parser.add_argument("--reference-src", type=Path, default=Path("src"))
    parser.add_argument("--candidate-src", type=Path, default=Path("src"))
    args = parser.parse_args()
    left, right = args.reference, args.candidate
    rule_sources = {source.resolve() / "kolach/metabolism/data/pathways.tsv"
                    for source in (args.reference_src, args.candidate_src)}
    originals, results = files(left, args.post), files(right, args.post)
    differences = originals ^ results
    identical = equivalent = 0
    for name in sorted(originals & results):
        a, b = left / name, right / name
        if a.read_bytes() == b.read_bytes() and name.name != "kolach_run.json":
            identical += 1
            print("identical", name)
        elif name.suffix in (".html", ".json") and (
            normalized(a, left, args.reference_src, rule_sources)
            == normalized(b, right, args.candidate_src, rule_sources)
        ):
            equivalent += 1
            print("metadata only", name)
        else:
            differences.add(name)
    print(f"{identical} byte-identical, {equivalent} metadata-only, {len(differences)} mismatches")
    if differences:
        raise SystemExit(f"Different or missing files: {sorted(map(str, differences))}")


if __name__ == "__main__":
    main()
