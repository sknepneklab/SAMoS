"""Support for the legacy SAMoS command-file (``.conf``) format.

The original SAMoS executable read a command file parsed with Boost Spirit.
That parser is gone. This module reads the same format and converts it into
an equivalent Python script that uses the SAMoS classes directly; running a
legacy file simply executes the converted script.

Command line::

    samos convert old.conf            # print the equivalent Python script
    samos convert old.conf -o run.py
    samos run old.conf                # run a legacy configuration
"""

from __future__ import annotations

import copy
import gc
import keyword
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Union

__all__ = ["Command", "parse", "parse_file", "convert", "run_file"]


@dataclass
class Command:
    name: str                       # e.g. "pair_potential"
    arg: Optional[str]              # e.g. "soft" (type / file / name), or None
    params: Dict[str, str] = field(default_factory=dict)  # flags have value ""
    line: int = 0


_KEY = re.compile(r"^[A-Za-z_][A-Za-z_0-9]*$")

# Commands whose argument is a type, file name, or object name, followed by optional {params}
_WITH_ARG = {
    "messages", "config", "box", "input", "read_bonds", "read_angles", "read_cell_boundary",
    "dump", "log", "constraint", "pair_potential", "pair_param", "pair_type_param",
    "external", "external_param", "bond", "bond_param", "angle", "angle_param",
    "pair_align", "align_param", "external_align", "external_align_param",
    "integrator", "disable", "population", "disable_population", "group",
    "timestep", "run", "ntypes",
}
# Commands that take only {params}
_PARAMS_ONLY = {"nlist", "zero_momentum"}


def _parse_params(text: str, line: int) -> Dict[str, str]:
    text = text.strip()
    if not (text.startswith("{") and text.endswith("}")):
        raise ValueError(f"line {line}: expected parameters in braces, got '{text}'")
    params: Dict[str, str] = {}
    for item in re.split(r"[;,]", text[1:-1]):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, value = (s.strip() for s in item.split("=", 1))
            value = "".join(value.split())
        else:
            key, value = item, ""
        if not _KEY.match(key):
            raise ValueError(f"line {line}: invalid parameter name '{key}'")
        # Like the original Boost Spirit parser, the first occurrence of a key wins
        # (e.g. "type=full; ...; type" in dumps: the flag is implied by the key).
        params.setdefault(key, value)
    return params


def parse(lines: Iterable[str]) -> List[Command]:
    """Parse the lines of a legacy command file."""
    commands: List[Command] = []
    for lineno, raw in enumerate(lines, start=1):
        text = raw.strip()
        if not text or text.startswith("#"):
            continue
        brace = text.find("{")
        head, ptext = (text[:brace], text[brace:]) if brace >= 0 else (text, "")
        parts = head.split()
        name = parts[0]
        if name in _PARAMS_ONLY:
            if len(parts) != 1:
                raise ValueError(f"line {lineno}: '{name}' takes only parameters")
            arg = None
        elif name in _WITH_ARG:
            if len(parts) != 2:
                raise ValueError(f"line {lineno}: '{name}' expects exactly one argument: {text}")
            arg = parts[1]
        else:
            raise ValueError(f"line {lineno}: unknown command '{name}'")
        params = _parse_params(ptext, lineno) if ptext else {}
        commands.append(Command(name, arg, params, lineno))
    return commands


def parse_file(path: Union[str, Path]) -> List[Command]:
    with open(path) as f:
        return parse(f)


# ---------------------------------------------------------------------------
# Translation to Python
# ---------------------------------------------------------------------------

def _value(text: str):
    """Convert a legacy parameter value to a Python value."""
    if text == "":
        return True
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        return text


def _call(func: str, *pos: str, named: Optional[Dict[str, str]] = None, params: Optional[Dict[str, object]] = None) -> str:
    """Format a call. ``pos`` and ``named`` are already Python source; ``params`` are values."""
    parts = list(pos)
    parts += [f"{k}={v}" for k, v in (named or {}).items()]
    if params:
        if all(k.isidentifier() and not keyword.iskeyword(k) for k in params):
            parts += [f"{k}={v!r}" for k, v in params.items()]
        else:  # some names (e.g. "lambda") are Python keywords
            parts.append("params={" + ", ".join(f"{k!r}: {v!r}" for k, v in params.items()) + "}")
    return f"{func}({', '.join(parts)})"


class _Translator:
    """Translates commands one at a time, keeping track of which objects exist."""

    def __init__(self) -> None:
        self.have = set()       # names of Python variables created so far
        self.periodic = False
        self.pending_dt: Optional[float] = None
        self.dt: Optional[float] = None
        self.has_dumps = False
        self.has_logs = False

    # helpers -------------------------------------------------------------
    def _opt(self, **names: str) -> Dict[str, str]:
        """Keyword arguments for the optional objects that exist."""
        return {k: v for k, v in names.items() if v in self.have}

    def _propagate(self, var: str, attr: str) -> List[str]:
        """After creating `var`, hand it to managers created earlier that use it."""
        users = {"nlist": ("integrators", "populations", "sim"), "pot": ("integrators", "sim"),
                 "aligner": ("integrators", "sim"), "populations": ("sim",)}
        return [f"{user}.{attr} = {var}" for user in users.get(var, ()) if user in self.have]

    def _ensure_msg(self) -> List[str]:
        if "msg" in self.have:
            return []
        self.have.add("msg")
        return ["msg = samos.Messenger('messages.msg')"]

    def _ensure(self, var: str, line: int) -> List[str]:
        if var in self.have:
            return []
        out: List[str] = []
        if var == "nlist":
            out.append("nlist = samos.NeighbourList(sys)  # default cutoff and padding")
            self.have.add("nlist")
            out += self._propagate("nlist", "nlist")
        elif var == "constraints":
            out.append("constraints = samos.Constrainer(sys)")
            self.have.add("constraints")
        elif var == "pot":
            out.append("pot = samos.Potential(sys)")
            self.have.add("pot")
            out += self._propagate("pot", "potential")
        elif var == "aligner":
            out.append("aligner = samos.Aligner(sys)")
            self.have.add("aligner")
            out += self._propagate("aligner", "aligner")
        elif var == "integrators":
            if "constraints" not in self.have:
                raise ValueError(f"line {line}: a constraint must be defined before adding integrators")
            out.append(_call("integrators = samos.IntegratorManager", "sys", "constraints",
                             named=self._opt(potential="pot", aligner="aligner", nlist="nlist")))
            self.have.add("integrators")
            if self.pending_dt is not None:
                out.append(f"integrators.set_dt({self.pending_dt!r})")
                self.pending_dt = None
        elif var == "populations":
            out.append(_call("populations = samos.PopulationManager", "sys", named=self._opt(nlist="nlist")))
            self.have.add("populations")
            out += self._propagate("populations", "populations")
        elif var == "sim":
            out += self._ensure("integrators", line)
            out.append(_call("sim = samos.Simulation", "sys", "integrators", "constraints",
                             named=self._opt(potential="pot", aligner="aligner", nlist="nlist", populations="populations")))
            self.have.add("sim")
            if self.has_dumps:
                out.append("for d in dumps:\n    sim.add_dump(d)")
            if self.has_logs:
                out.append("for l in logs:\n    sim.add_log(l)")
        return out

    def _set_dt(self, dt: float) -> List[str]:
        if dt == self.dt:
            return []
        self.dt = dt
        if "integrators" in self.have:
            return [f"integrators.set_dt({dt!r})"]
        self.pending_dt = dt
        return []

    # translation -------------------------------------------------------------
    def translate(self, c: Command) -> List[str]:
        p = {k: _value(v) for k, v in c.params.items()}
        n = c.name
        out: List[str] = []
        if n == "messages":
            if "msg" in self.have:
                raise ValueError(f"line {c.line}: 'messages' must come before any command that uses the messenger")
            self.have.add("msg")
            return [f"msg = samos.Messenger({c.arg!r})"]
        if n == "config":
            return self._ensure_msg() + [f"msg.add_config_file({c.arg!r}, {c.params.get('type', 'xml')!r})"]
        if n == "box":
            if c.arg not in ("periodic", "fixed"):
                raise ValueError(f"line {c.line}: unknown box type '{c.arg}'")
            self.periodic = c.arg == "periodic"
            self.have.add("box")
            return [_call("box = samos.Box", *(repr(float(p.get(k, 10.0))) for k in ("lx", "ly", "lz")))]
        if n == "input":
            if "box" not in self.have:
                raise ValueError(f"line {c.line}: the box must be defined before reading the input")
            out = self._ensure_msg()
            self.have.add("sys")
            named = {"periodic": "True"} if self.periodic else {}
            return out + [_call("sys = samos.System", repr(c.arg), "box", "msg", named=named)]
        if n == "timestep":
            return self._set_dt(float(c.arg))
        if "sys" not in self.have:
            raise ValueError(f"line {c.line}: the system must be read in (input) before '{n}'")
        if n in ("read_bonds", "read_angles", "read_cell_boundary"):
            return [f"sys.{n}({c.arg!r})"]
        if n == "group":
            return [_call("sys.add_group", repr(c.arg), params=p)]
        if n == "zero_momentum":
            return [f"sys.zero_momentum({c.params.get('group', 'all')!r})"]
        if n == "ntypes":
            return [f"sys.set_ntypes({int(c.arg)})"]
        if n == "nlist":
            self.have.add("nlist")
            return [_call("nlist = samos.NeighbourList", "sys", params=p)] + self._propagate("nlist", "nlist")
        if n == "constraint":
            return self._ensure("constraints", c.line) + [_call("constraints.add", repr(c.arg), params=p)]
        if n == "pair_potential":
            out = self._ensure("nlist", c.line) + self._ensure("pot", c.line)
            return out + [_call("pot.add_pair", repr(c.arg), "nlist", params=p)]
        if n in ("external", "bond", "angle"):
            method = {"external": "add_external", "bond": "add_bond", "angle": "add_angle"}[n]
            return self._ensure("pot", c.line) + [_call(f"pot.{method}", repr(c.arg), params=p)]
        if n in ("pair_param", "pair_type_param", "external_param", "bond_param", "angle_param"):
            method = {"pair_param": "set_pair_params", "pair_type_param": "set_pair_type_params",
                      "external_param": "set_external_params", "bond_param": "set_bond_params",
                      "angle_param": "set_angle_params"}[n]
            return self._ensure("pot", c.line) + [_call(f"pot.{method}", repr(c.arg), params=p)]
        if n == "pair_align":
            out = self._ensure("nlist", c.line) + self._ensure("aligner", c.line)
            return out + [_call("aligner.add_pair", repr(c.arg), "nlist", params=p)]
        if n == "external_align":
            return self._ensure("aligner", c.line) + [_call("aligner.add_external", repr(c.arg), params=p)]
        if n in ("align_param", "external_align_param"):
            method = "set_pair_params" if n == "align_param" else "set_external_params"
            return self._ensure("aligner", c.line) + [_call(f"aligner.{method}", repr(c.arg), params=p)]
        if n == "integrator":
            if "dt" in p:  # very old files set the time step per integrator; it is now global
                out += self._set_dt(float(p.pop("dt")))
            out += self._ensure("integrators", c.line)
            return out + [_call("integrators.add", repr(c.arg), params=p)]
        if n == "disable":
            group = c.params.get("group", "all")
            return [_call("integrators.remove", repr(c.arg), *([repr(group)] if group != "all" else []))]
        if n == "population":
            return self._ensure("populations", c.line) + [_call("populations.add", repr(c.arg), params=p)]
        if n == "disable_population":
            group = c.params.get("group", "all")
            return [_call("populations.remove", repr(c.arg), *([repr(group)] if group != "all" else []))]
        if n == "dump":
            obj = _call("samos.Dump", "sys", repr(c.arg), *(["nlist"] if "nlist" in self.have else []), params=p)
            if "sim" in self.have:
                return [f"sim.add_dump({obj})"]
            if not self.has_dumps:
                self.has_dumps = True
                out.append("dumps = []")
            return out + [f"dumps.append({obj})"]
        if n == "log":
            obj = _call("samos.Logger", "sys", repr(c.arg), named=self._opt(potential="pot", aligner="aligner"), params=p)
            if "sim" in self.have:
                return [f"sim.add_log({obj})"]
            if not self.has_logs:
                self.has_logs = True
                out.append("logs = []")
            return out + [f"logs.append({obj})"]
        if n == "run":
            return self._ensure("sim", c.line) + [f"sim.run({int(c.arg)})"]
        raise ValueError(f"line {c.line}: cannot translate '{n}'")


def _translate_comment(body: str, state: _Translator) -> Optional[str]:
    """Best-effort translation of a commented-out command (without changing the state)."""
    try:
        cmds = parse([body])
        if not cmds:
            return None
        lines = copy.deepcopy(state).translate(cmds[0])
        return lines[-1] if lines else None
    except (ValueError, KeyError):
        return None


def convert(lines: Iterable[str], source_name: str = "") -> str:
    """Convert a legacy command file into a Python script.

    Comments and blank lines of the original file are preserved; commented-out
    commands are translated as well, where possible.
    """
    lines = list(lines)
    commands = {c.line: c for c in parse(lines)}
    t = _Translator()

    out: List[str] = ["#!/usr/bin/env python"]
    what = f"the legacy SAMoS configuration file {source_name}" if source_name else "a legacy SAMoS configuration file"
    out += [f'"""Converted from {what}."""', "", "import samos", ""]
    for lineno, raw in enumerate(lines, start=1):
        text = raw.strip()
        if lineno in commands:
            out += t.translate(commands[lineno])
        elif not text:
            if out[-1] != "":
                out.append("")
        else:
            body = text.lstrip("#").strip()
            converted = _translate_comment(body, t) if body else None
            out.append("# " + (converted or body) if body else "#")
    out.append("")
    return "\n".join(out)


def run_file(path: Union[str, Path], verbose: bool = True) -> None:
    """Execute a legacy command file (relative paths are resolved from the current directory)."""
    path = Path(path)
    script = convert(path.read_text().splitlines(), source_name=path.name)
    if not verbose:
        script = re.sub(r"^sim\.run\((\d+)\)$", r"sim.run(\1, verbose=False)", script, flags=re.M)
    namespace: Dict[str, object] = {"__name__": "__samos_legacy__"}
    try:
        exec(compile(script, str(path), "exec"), namespace)
    finally:
        # Destroy all objects now so that every output file is flushed and closed
        namespace.clear()
        gc.collect()
