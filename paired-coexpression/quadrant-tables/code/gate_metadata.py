"""Read archived gate geometry for the two predeclared adjacent-plot links.

Only the descriptor and length-prefixed GatingHierarchy files are opened.
The caller supplies the previously tabulated, closing quadrant counts. These
metadata establish geometric compatibility conditional on those counts and
the archived channel mapping. They do not verify individual memberships.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

_CHANNEL = {"CD4": "APC-A", "CD8": "AF700-A", "CD27": "PC7-A",
            "CD28": "ECD-A", "CD57": "PB-A", "PD1": "PC5.5-A"}
_PLOTS = (("CD27", "CD28"), ("CD57", "CD27"), ("CD57", "PD1"))
_LINKS = {"CD27": _PLOTS[:2], "CD57": _PLOTS[1:]}
_OPAQUE = re.compile(r"([0-9]+)_(FORT|R1|R2)_(d[0-9]{3})_(s[0-9]{3})_(navios|lx)\.pb")
_EXPANDED = re.compile(
    r"(FORT|R1|R2)_(d[0-9]{3})_(s[0-9]{3})_(comp-manual|raw)_ungated_none_Inf_"
    r"(navios|lx)_12-panel\.flowWorkspace_gatingset"
)


class _Unsupported(Exception):
    """A common one-dimensional positive set cannot be inferred."""


def _index(root):
    # Index paths only. Do not open any companion tables, FCS or HDF5 files.
    paths = {}
    if root is None:
        return paths
    root = Path(root)
    if not root.is_dir():
        raise ValueError("Gate input must be a directory")
    for file in root.rglob("*.pb"):
        match = _OPAQUE.fullmatch(file.name)
        if match:
            # The historical extractor numbered same-key members from zero.
            if match[1] != "0":
                raise ValueError("Nonunique source hierarchy in gate input")
            key = match.groups()[1:]
        elif file.name == "V1.pb" and (match := _EXPANDED.fullmatch(file.parent.name)):
            study, donor, specimen, kind, inst = match.groups()
            tag = ("gatingsets.panel.manualcomp" if study == "FORT"
                   else "gatingsets.compensation.panel.manualcomp")
            if (kind != ("comp-manual" if study == "FORT" else "raw")
                    or file.parts[-7:-2] != ("gatingsets", study, tag, inst, specimen)):
                raise ValueError("Contradictory expanded gate path")
            key = study, donor, specimen, inst
        else:
            continue
        if key in paths:
            raise ValueError("Ambiguous gate metadata join. Select one saved input tree.")
        paths[key] = file
    return paths


def _message_class(descriptor):
    try:
        from google.protobuf import descriptor_pb2, descriptor_pool, message_factory
    except ImportError as exc:
        raise ValueError("Use the existing environment with google.protobuf for metadata") from exc
    try:
        ds = descriptor_pb2.FileDescriptorSet.FromString(Path(descriptor).read_bytes())
        pool = descriptor_pool.DescriptorPool()
        for item in ds.file:
            pool.Add(item)
        return message_factory.GetMessageClass(pool.FindMessageTypeByName("pb.GatingHierarchy"))
    except Exception as exc:
        raise ValueError("Cannot load the saved GatingSet descriptor") from exc


def _hierarchy(file, message):
    buf = file.read_bytes()
    size = 0
    for i, byte in enumerate(buf[:5]):
        size |= (byte & 127) << (7 * i)
        if byte < 128:
            break
    else:
        raise ValueError("Missing gate length prefix")
    if not size or size != len(buf) - i - 1:
        raise ValueError("Invalid gate payload length")
    try:
        tree = message.FromString(buf[i + 1:])
    except Exception as exc:
        raise ValueError("Unreadable gate metadata") from exc
    if tree.trans.tp or tree.comp.spillOver:
        raise _Unsupported
    nodes = tree.tree.node
    if not nodes or nodes[0].node.thisName != "root":
        raise ValueError("Invalid gate root")
    names, gates = [""], {}
    for i, node in enumerate(nodes[1:], 1):
        label = node.node.thisName
        if not label or "/" in label or not 0 <= node.parent < i:
            raise ValueError("Invalid gate hierarchy")
        path = names[node.parent] + "/" + label
        if path in gates:
            raise ValueError("Ambiguous gate path")
        names.append(path)
        gates[path] = node.node.thisGate
    return gates


def _rectangle(gates, name, markers):
    gate = gates[name]
    axes = gate.pg.param
    if (gate.type != 5 or not gate.isTransformed or gate.isGained or gate.neg
            or tuple(axes.params) != tuple(_CHANNEL[x] for x in markers)
            or len(axes.vertices) != 2):
        raise _Unsupported
    low, high = axes.vertices
    bounds = ((low.x, high.x), (low.y, high.y))
    if any(not lo <= hi for lo, hi in bounds):
        raise _Unsupported
    return bounds


def _cut(gates, parent, plot, shared):
    p = f"/Singlets/CD45+/CD3+/{parent}+"
    _rectangle(gates, p, ("CD4", "CD8"))
    x, y = plot
    # Check both axes and all signs, including the unbounded sides. In the
    # original closed-rectangle convention the positive side includes its cut.
    for signs in ("++", "+-", "-+", "--"):
        name = f"{p}/{parent}+ {x}{signs[0]} {y}{signs[1]}"
        limits = _rectangle(gates, name, plot)
        if signs == "++":
            cuts = (limits[0][0], limits[1][0])
            if not all(map(math.isfinite, cuts)):
                raise _Unsupported
        for sign, cut, axis in zip(signs, cuts, limits):
            if axis != ((cut, math.inf) if sign == "+" else (-math.inf, cut)):
                raise _Unsupported
    return cuts[plot.index(shared)]


def _geometry(gates, parent, shared):
    try:
        left, right = (_cut(gates, parent, p, shared) for p in _LINKS[shared])
        return left, right
    except KeyError:
        return "missing"
    except _Unsupported:
        return "unsupported"


class GateReader:
    """Index once, parse each requested hierarchy once, retain only derived cuts."""

    def __init__(self, input_dir: Path, descriptor: Path):
        self._files = _index(input_dir)
        self._descriptor = descriptor
        self._message = None
        self._cache = {}

    def classify(self, study: str, donor: str, specimen: str, inst: str,
                 parent: str, shared: str, n: int, b: int, d: int) -> str:
        """b and d are shared-positive counts in the left and right plots."""
        donor = donor.removeprefix(study + "_")
        specimen = specimen.removeprefix(study + "_")
        if (study not in ("FORT", "R1", "R2") or inst not in ("navios", "lx")
                or not re.fullmatch(r"d[0-9]{3}", donor)
                or not re.fullmatch(r"s[0-9]{3}", specimen)
                or parent not in ("CD4", "CD8") or shared not in _LINKS):
            raise ValueError("Invalid gate request key")
        if not (n > 0 and 0 <= b <= n and 0 <= d <= n):
            raise ValueError("Invalid shared-positive counts")
        key = study, donor, specimen, inst
        if key not in self._files or self._descriptor is None:
            return "missing"
        if key not in self._cache:
            if self._message is None:
                self._message = _message_class(self._descriptor)
            try:
                gates = _hierarchy(self._files[key], self._message)
            except _Unsupported:
                self._cache[key] = None
            else:
                self._cache[key] = {(p, m): _geometry(gates, p, m)
                                    for p in ("CD4", "CD8") for m in _LINKS}
        if self._cache[key] is None:
            return "unsupported"
        detail = self._cache[key][parent, shared]
        if isinstance(detail, str):
            return detail
        left, right = detail
        # A lower threshold cannot have fewer positives. Different cuts may
        # give equal counts. Never promote those to equal-cut evidence.
        if (left <= right and b < d) or (left >= right and b > d):
            raise ValueError("Shared-positive counts contradict archived cut order")
        return "equal_cut" if left == right else "nested_cut"
