"""Locate run artifacts and check provenance before reusing optional results."""
from dataclasses import dataclass
from functools import cached_property
import json
from pathlib import Path

from kolach.run.genomes import MARKERS_TABLE
from kolach.run.layout import ANNOTATIONS, read_path
from kolach.run.manifest import RUN_MANIFEST, sha256

SPECIALISATION_METADATA = "kolach_specialisation_metadata.json"


def _mapping(value, field: str) -> dict:
    if value is None:
        return {}
    if not isinstance(value, dict):
        raise ValueError(f"Invalid run metadata, expected an object for {field}")
    return value


def read_object(path: Path) -> dict:
    """Missing metadata is normal for older runs."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return {}
    except ValueError as exc:
        raise ValueError(f"Invalid metadata in {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError(f"Expected a JSON object in {path}")
    return data


@dataclass(frozen=True)
class RunDirectory:
    root: Path
    selected: Path | None = None

    @cached_property
    def annotations(self) -> Path:
        organized = read_path(self.root, ANNOTATIONS)
        legacy = self.root / ANNOTATIONS
        return legacy if not organized.is_file() and legacy.is_file() else organized

    def path(self, name: str) -> Path:
        # Avoid combining a modern annotation table with leftover flat results.
        if self.annotations != read_path(self.root, ANNOTATIONS):
            return self.root / name
        return read_path(self.root, name)

    @cached_property
    def manifest(self) -> dict:
        return read_object(self.root / RUN_MANIFEST)

    @cached_property
    def metadata(self) -> dict:
        return read_object(self.path(SPECIALISATION_METADATA))

    @cached_property
    def annotation_hash(self) -> str:
        return sha256(self.selected if self.selected is not None else self.annotations)

    @cached_property
    def settings(self) -> dict:
        return _mapping(self.manifest.get("settings"), "settings")

    @cached_property
    def standalone(self) -> bool:
        """A standalone specialisation must record the input and postdate annotate."""
        metadata = self.path(SPECIALISATION_METADATA)
        return bool(self.manifest and metadata.is_file()
                    and metadata.stat().st_mtime_ns > (self.root / RUN_MANIFEST).stat().st_mtime_ns
                    and self.input_hash("annotations"))

    def input_hash(self, name: str) -> str | None:
        inputs = _mapping(self.metadata.get("inputs"), "inputs")
        return _mapping(inputs.get(name), name).get("sha256")

    def recorded_hash(self, path: Path) -> str | None:
        outputs = _mapping(self.manifest.get("outputs"), "outputs")
        if not outputs or not path.is_relative_to(self.root):
            return None
        key = path.relative_to(self.root).as_posix()
        return _mapping(outputs.get(key), key).get("sha256")

    def current_prediction(self, path: Path) -> bool:
        """Only reuse predicted genes from this genome-input run."""
        if not path.is_file() or self.manifest.get("input_type") == "protein":
            return False
        if not self.manifest.get("outputs"):
            return True
        expected = self.recorded_hash(path)
        return bool(expected and sha256(path) == expected)

    def matches_annotations(self) -> bool:
        expected = self.input_hash("annotations")
        return not expected or ((self.selected is not None or self.annotations.is_file())
                                and self.annotation_hash == expected)

    def allows_specialisations(self) -> bool:
        if self.settings.get("add_specialisations") is False and not self.standalone:
            return False
        expected = self.recorded_hash(self.annotations)
        return (not expected or self.annotation_hash == expected) and self.matches_annotations()

    def artifact_problem(self, candidate: Path) -> str | None:
        """Test an individual file after checking the run and its annotations."""
        expected = self.recorded_hash(candidate)
        if expected:
            # A copy can alter timestamps. Never let mtimes override a digest.
            return None if sha256(candidate) == expected else "does not match its recorded SHA-256"
        if candidate == self.path(MARKERS_TABLE):
            marker_hash = self.input_hash("markers")
            if marker_hash:
                return None if sha256(candidate) == marker_hash else "does not match the recorded markers"
        if self.standalone:
            manifest_time = (self.root / RUN_MANIFEST).stat().st_mtime_ns
            metadata_time = self.path(SPECIALISATION_METADATA).stat().st_mtime_ns
            if manifest_time < candidate.stat().st_mtime_ns <= metadata_time:
                return None
        if self.settings.get("add_specialisations") is False:
            return "predates the current run or lacks matching specialisation metadata"
        if self.manifest.get("outputs"):
            return "is absent from the run manifest"
        return None

    def discover(self, name: str) -> Path | None:
        """Accept legacy tables, checking recorded digests whenever supplied."""
        candidate = self.path(name)
        if not candidate.is_file():
            return None
        if (self.selected is not None and self.annotations.is_file()
                and self.selected.resolve() != self.annotations.resolve()
                and sha256(self.annotations) != self.annotation_hash):
            raise ValueError(f"{candidate} does not match the selected annotation table {self.selected}")
        if not self.allows_specialisations():
            raise ValueError(f"{candidate} does not belong to the current annotation run")
        problem = self.artifact_problem(candidate)
        if problem:
            raise ValueError(f"{candidate} {problem}")
        return candidate
