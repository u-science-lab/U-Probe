"""Helper for writing UPL plugins (external measurements and selection steps).

A plugin is a few decorated functions; the ``extern`` block and the wire protocol
(``compiler/spec/extern.md``, section 4) are derived from them::

    from typing import Literal
    from upl_plugin import Plugin, Seq, Conditions, C

    p = Plugin("demo", version="0.1.0")

    @p.measure
    def toy_tm(s: Seq, at: Conditions, model: Literal["basic", "salt"] = "basic") -> C:
        ...

    if __name__ == "__main__":
        p.run()      # `python plugin.py --describe` prints the extern block

Standard library only; Python >= 3.9.

Measurements are called once per item with keyword arguments: the batch arguments plus the
item's ``seq`` fields. They return the value, or ``(value, {"detail": ...})``. An exception
becomes the error of that item. Steps receive the list of candidate dicts as first positional
argument and return the identifiers to keep. A step parameter of type ``Measure`` is not
taken from the request arguments: the helper reads it from each candidate under the
parameter's name and passes the list of values, aligned with ``candidates``.
"""

import inspect
import json
import math
import operator
import sys
import typing

__all__ = [
    "Plugin", "Seq", "Conditions", "Measure",
    "Nt", "C", "M", "MM", "UM", "NM", "KcalPerMol",
]
__version__ = "0.1.0"

PROTOCOL = 1


class Seq(str):
    """A sequence parameter: sent per item, upper-case DNA letters."""
    _upl_type = "seq"


class Conditions(dict):
    """A conditions block: arrives as a dict of numbers in base units."""
    _upl_type = "conditions"


class Measure(float):
    """Steps only: the values of an already computed measurement."""
    _upl_type = "measure"


class _Unit(float):
    """A quantity delivered in the unit of the subclass."""
    _upl_unit = ""


class Nt(_Unit):
    _upl_unit = "nt"


class C(_Unit):
    _upl_unit = "C"


class M(_Unit):
    _upl_unit = "M"


class MM(_Unit):
    _upl_unit = "mM"


class UM(_Unit):
    _upl_unit = "uM"


class NM(_Unit):
    _upl_unit = "nM"


class KcalPerMol(_Unit):
    _upl_unit = "kcal/mol"


_FLAG_ORDER = ("heavy", "reference", "per_target")


def _is_word(text):
    return isinstance(text, str) and text.isidentifier() and text.isascii()


def _type_of(annotation, where):
    """Return (kind, text): kind is seq/int/float/bool/conditions/measure/unit/words."""
    if annotation is bool:
        return "bool", "bool"
    if annotation is int:
        return "int", "int"
    if annotation is float:
        return "float", "float"
    if isinstance(annotation, type):
        if issubclass(annotation, _Unit) and annotation._upl_unit:
            return "unit", annotation._upl_unit
        marker = getattr(annotation, "_upl_type", None)
        if marker:
            return marker, marker
    if typing.get_origin(annotation) is typing.Literal:
        words = typing.get_args(annotation)
        if words and all(_is_word(w) for w in words):
            return "words", " | ".join(words)
        raise TypeError("%s: a Literal type must list words (identifiers)" % where)
    if annotation is str:
        raise TypeError(
            "%s: `str` is not a UPL type; use Seq for a sequence or "
            "typing.Literal[...] for a closed set of words" % where)
    raise TypeError("%s: unsupported type %r" % (where, annotation))


def _number(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError("expected a number, got %r" % (value,))
    if isinstance(value, float):
        if not math.isfinite(value):
            raise TypeError("expected a finite number, got %r" % (value,))
        if value.is_integer():
            return str(int(value))
        return repr(float(value))
    return str(int(value))


def _default_text(kind, text, value, where):
    try:
        if kind == "bool":
            if not isinstance(value, bool):
                raise TypeError("expected True or False, got %r" % (value,))
            return "true" if value else "false"
        if kind == "int":
            if isinstance(value, bool) or not isinstance(value, int):
                raise TypeError("expected an integer, got %r" % (value,))
            return str(value)
        if kind == "float":
            return _number(value)
        if kind == "unit":
            return "%s %s" % (_number(value), text)
        if kind == "words":
            if value not in text.split(" | "):
                raise TypeError("%r is not one of %s" % (value, text))
            return value
    except TypeError as e:
        raise TypeError("%s: bad default: %s" % (where, e))
    raise TypeError("%s: a parameter of type `%s` cannot have a default" % (where, text))


class _Function(object):
    def __init__(self, kind, fn, flags):
        self.kind = kind
        self.fn = fn
        self.name = fn.__name__
        self.flags = [f for f in _FLAG_ORDER if flags.get(f)]
        self.params = []          # (name, kind, type text, default text or None)
        self.ret_kind = None
        self.ret_text = None
        try:
            hints = typing.get_type_hints(fn)
        except Exception:
            hints = dict(getattr(fn, "__annotations__", {}))
        parameters = list(inspect.signature(fn).parameters.values())
        if kind == "step":
            if not parameters:
                raise TypeError(
                    "step `%s`: the first parameter must receive the candidates" % self.name)
            parameters = parameters[1:]
        for parameter in parameters:
            where = "%s `%s`, parameter `%s`" % (kind, self.name, parameter.name)
            if parameter.kind in (parameter.VAR_POSITIONAL, parameter.VAR_KEYWORD):
                raise TypeError("%s: *args and **kwargs are not supported" % where)
            if parameter.name == "reference" and "reference" in self.flags:
                continue
            if parameter.name not in hints:
                raise TypeError("%s: missing type annotation" % where)
            pkind, text = _type_of(hints[parameter.name], where)
            if pkind == "measure" and kind != "step":
                raise TypeError("%s: `measure` parameters are for steps only" % where)
            default = None
            if parameter.default is not parameter.empty:
                default = _default_text(pkind, text, parameter.default, where)
            self.params.append((parameter.name, pkind, text, default))
        if kind == "measure":
            where = "measure `%s`, return type" % self.name
            if "return" not in hints:
                raise TypeError("%s: missing annotation (int, float, bool or a unit)" % where)
            self.ret_kind, self.ret_text = _type_of(hints["return"], where)
            if self.ret_kind not in ("int", "float", "bool", "unit"):
                raise TypeError("%s: must be int, float, bool or a unit" % where)
        self.batch_params = set(
            name for name, pkind, _, _ in self.params if pkind not in ("seq", "measure"))
        self.measure_params = [name for name, pkind, _, _ in self.params if pkind == "measure"]

    def signature(self):
        parts = []
        for name, _, text, default in self.params:
            part = "%s: %s" % (name, text)
            if default is not None:
                part += " = %s" % default
            parts.append(part)
        out = "%s %s(%s)" % (self.kind, self.name, ", ".join(parts))
        if self.kind == "measure":
            out += " -> %s" % self.ret_text
        for flag in self.flags:
            out += " " + flag
        return out

    def coerce(self, value):
        """Check a measurement result against the declared return type."""
        if self.ret_kind == "bool":
            if not isinstance(value, bool):
                raise TypeError("result %r is not a bool" % (value,))
            return value
        if self.ret_kind == "int":
            if isinstance(value, bool):
                raise TypeError("result %r is not an int" % (value,))
            return operator.index(value)
        if isinstance(value, bool):
            raise TypeError("result %r is not a number" % (value,))
        number = float(value)
        if not math.isfinite(number):
            raise ValueError("result is not a finite number")
        return number


class _BatchError(Exception):
    """Fails the whole request with ``ok: false``."""


class Plugin(object):
    def __init__(self, name, version="0"):
        if not _is_word(name):
            raise ValueError("plugin name %r is not an identifier" % (name,))
        self.name = name
        self.version = str(version)
        self._functions = {}      # name -> _Function, in registration order
        self._allow_nan = False   # tests only: let NaN reach the wire

    # ---- registration ----

    def _register(self, kind, fn, flags):
        function = _Function(kind, fn, flags)
        if function.name in self._functions:
            raise ValueError("function `%s` is registered twice" % function.name)
        self._functions[function.name] = function
        return fn

    def measure(self, fn=None, heavy=False, reference=False):
        """Register a measurement: ``@p.measure`` or ``@p.measure(heavy=True)``."""
        flags = {"heavy": heavy, "reference": reference}
        if fn is not None:
            return self._register("measure", fn, flags)
        return lambda f: self._register("measure", f, flags)

    def step(self, fn=None, per_target=False, reference=False):
        """Register a selection step: ``@p.step`` or ``@p.step(per_target=True)``."""
        flags = {"per_target": per_target, "reference": reference}
        if fn is not None:
            return self._register("step", fn, flags)
        return lambda f: self._register("step", f, flags)

    # ---- description ----

    def signatures(self):
        """The canonical signature strings, in registration order."""
        return [f.signature() for f in self._functions.values()]

    def describe(self):
        """The ``extern`` block to paste into a UPL file."""
        kinds = set(f.kind for f in self._functions.values())
        align = len(kinds) == 2
        lines = ["extern %s {" % self.name]
        for function in self._functions.values():
            text = function.signature()
            if align and function.kind == "step":
                text = "step    " + text[len("step "):]
            lines.append("  " + text)
        lines.append("}")
        return "\n".join(lines)

    # ---- wire protocol ----

    def handle(self, request):
        """Answer one request (a dict); returns the response dict."""
        rid = request.get("id") if isinstance(request, dict) else None
        try:
            if not isinstance(request, dict):
                raise _BatchError("the request is not a JSON object")
            op = request.get("op")
            if op == "hello":
                return {"id": rid, "ok": True, "plugin": self.name, "version": self.version,
                        "protocol": PROTOCOL, "signatures": self.signatures()}
            if op == "bye":
                return {"id": rid, "ok": True}
            if op in ("measure", "step"):
                function = self._functions.get(request.get("fn"))
                if function is None or function.kind != op:
                    raise _BatchError("unknown %s `%s`" % (op, request.get("fn")))
                args = request.get("args") or {}
                unknown = sorted(a for a in args if a not in function.batch_params)
                if unknown:
                    raise _BatchError("%s `%s`: unknown argument `%s`"
                                      % (op, function.name, unknown[0]))
                if op == "measure":
                    return self._measure(rid, function, args, request)
                return self._step(rid, function, args, request)
            raise _BatchError("unknown op `%s`" % (op,))
        except _BatchError as e:
            return {"id": rid, "ok": False, "error": str(e)}
        except Exception as e:  # a step function failed, or a malformed request
            return {"id": rid, "ok": False, "error": "%s: %s" % (type(e).__name__, e)}

    def _measure(self, rid, function, args, request):
        results = []
        details = {}
        for item in request.get("items") or []:
            k = item.get("k")
            kwargs = dict(args)
            for key, value in item.items():
                if key != "k":
                    kwargs[key] = value
            if "reference" in function.flags:
                kwargs["reference"] = request.get("reference")
            try:
                out = function.fn(**kwargs)
                detail = None
                if isinstance(out, tuple) and len(out) == 2 and isinstance(out[1], dict):
                    out, detail = out
                value = function.coerce(out)
            except Exception as e:
                results.append({"k": k, "error": str(e) or type(e).__name__})
                continue
            results.append({"k": k, "v": value})
            if detail is not None:
                details[str(k)] = detail
        response = {"id": rid, "ok": True, "results": results}
        if details:
            response["details"] = details
        return response

    def _step(self, rid, function, args, request):
        candidates = request.get("candidates") or []
        if "per_target" in function.flags:
            groups = {}
            for candidate in candidates:
                groups.setdefault(candidate.get("target"), []).append(candidate)
            groups = list(groups.values())     # dicts keep first-seen order
        else:
            groups = [candidates]
        keep = []
        for group in groups:
            kwargs = dict(args)
            for name in function.measure_params:
                kwargs[name] = [candidate.get(name) for candidate in group]
            if "reference" in function.flags:
                kwargs["reference"] = request.get("reference")
            keep.extend(str(i) for i in function.fn(group, **kwargs))
        return {"id": rid, "ok": True, "keep": keep}

    def _send(self, out, response):
        try:
            text = json.dumps(response, allow_nan=self._allow_nan)
        except (TypeError, ValueError) as e:
            text = json.dumps({"id": response.get("id"), "ok": False,
                               "error": "the answer cannot be written as JSON: %s" % e})
        out.write(text.encode("utf-8") + b"\n")
        out.flush()

    def run(self, argv=None):
        """``--describe`` prints the extern block; otherwise speak the wire protocol on
        standard input and output until ``bye`` or end of input. Exits the process."""
        argv = sys.argv[1:] if argv is None else list(argv)
        if "--describe" in argv:
            sys.stdout.write(self.describe() + "\n")
            sys.stdout.flush()
            sys.exit(0)
        if argv:
            sys.stderr.write("usage: %s [--describe]\n" % sys.argv[0])
            sys.exit(2)
        out = sys.stdout.buffer
        source = sys.stdin.buffer
        # Whatever the plugin's functions print goes to standard error, not into the protocol.
        saved = sys.stdout
        sys.stdout = sys.stderr
        try:
            while True:
                raw = source.readline()
                if not raw:
                    break
                if not raw.strip():
                    continue
                try:
                    request = json.loads(raw.decode("utf-8"))
                except ValueError as e:
                    self._send(out, {"id": None, "ok": False,
                                     "error": "the request is not JSON: %s" % e})
                    continue
                self._send(out, self.handle(request))
                if isinstance(request, dict) and request.get("op") == "bye":
                    break
        except BrokenPipeError:
            pass
        finally:
            sys.stdout = saved
        sys.exit(0)
