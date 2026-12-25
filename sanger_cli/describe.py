"""CLI self-discovery and LLM tool-calling schema introspection."""

from __future__ import annotations

import argparse
from dataclasses import asdict
from typing import Any, Dict, List, Optional, Tuple

from .blast_providers import get_all_providers
from .pipeline import PIPELINE_PRESETS


def _action_type_name(action: argparse.Action) -> str:
    if isinstance(action, (argparse._StoreTrueAction, argparse._StoreFalseAction)):
        return "boolean"
    if action.type is int:
        return "integer"
    if action.type is float:
        return "number"
    if action.type is str:
        return "string"
    if action.type is not None:
        return getattr(action.type, "__name__", str(action.type))
    return "string"


def _json_safe(val: Any) -> Any:
    if val is None or isinstance(val, (bool, int, float, str)):
        return val
    if val is argparse.SUPPRESS:
        return None
    if isinstance(val, (list, tuple)):
        return [_json_safe(v) for v in val]
    if isinstance(val, dict):
        return {str(k): _json_safe(v) for k, v in val.items()}
    return str(val)


def _introspect_parser(name: str, parser: argparse.ArgumentParser) -> Dict[str, Any]:
    arguments: List[Dict[str, Any]] = []
    properties: Dict[str, Any] = {}
    required_props: List[str] = []

    for action in parser._actions:
        if isinstance(action, (argparse._HelpAction, argparse._VersionAction)):
            continue
        is_flag = isinstance(
            action, (argparse._StoreTrueAction, argparse._StoreFalseAction, argparse._CountAction)
        )
        type_name = _action_type_name(action)
        choices = [_json_safe(c) for c in action.choices] if action.choices is not None else None
        default = _json_safe(action.default)
        is_positional = len(action.option_strings) == 0
        is_optional_nargs = action.nargs in ("*", "?", argparse.OPTIONAL, argparse.ZERO_OR_MORE)
        if is_positional:
            is_required = not is_optional_nargs
        else:
            is_required = bool(getattr(action, "required", False))
        help_text = "" if action.help in (None, argparse.SUPPRESS) else str(action.help)

        arg_info: Dict[str, Any] = {
            "flags": list(action.option_strings) if action.option_strings else [action.dest],
            "dest": action.dest,
            "type": type_name,
            "choices": choices,
            "default": default,
            "required": is_required,
            "help": help_text,
            "is_flag": is_flag,
        }
        arguments.append(arg_info)

        # Build JSON Schema property for LLM tool-calling compatibility
        if action.nargs in ("*", "+", argparse.ZERO_OR_MORE, argparse.ONE_OR_MORE):
            prop: Dict[str, Any] = {
                "type": "array",
                "items": {"type": type_name},
            }
        else:
            prop = {"type": type_name}
        if help_text:
            prop["description"] = help_text
        if choices is not None:
            prop["enum"] = choices
        if default is not None:
            prop["default"] = default
        properties[action.dest] = prop
        if is_required:
            required_props.append(action.dest)

    input_schema: Dict[str, Any] = {
        "type": "object",
        "properties": properties,
        "required": required_props,
        "additionalProperties": False,
    }

    return {
        "name": name,
        "help": (parser.description or parser.format_usage().strip()).strip(),
        "arguments": arguments,
        "input_schema": input_schema,
    }


def describe_presets() -> List[Dict[str, Any]]:
    """Return serializable metadata for all built-in pipeline presets."""
    return [asdict(preset) for preset in PIPELINE_PRESETS.values()]


def describe_providers() -> List[Dict[str, Any]]:
    """Return serializable metadata for all built-in and custom BLAST providers."""
    out: List[Dict[str, Any]] = []
    for spec in get_all_providers():
        out.append(
            {
                "key": spec.key,
                "default_db": spec.default_db,
                "sub_dbs": list(spec.sub_dbs),
                "is_local": bool(spec.is_local),
                "is_custom": bool(spec.is_custom),
                "display_name": spec.display_name or spec.key,
                "display_desc": spec.display_desc or "",
                "db_path": spec.db_path or "",
                "api_url": spec.api_url or "",
            }
        )
    return out


def describe_cli(command: Optional[str] = None) -> Dict[str, Any]:
    """Introspect ``build_subcommand_parsers()`` and return structured CLI metadata."""
    from .cli import build_subcommand_parsers

    parsers = build_subcommand_parsers()
    if command is not None:
        key = command.strip().lower()
        if key not in parsers:
            raise KeyError(
                f"Unknown subcommand {command!r}. Available: {', '.join(sorted(parsers.keys()))}"
            )
        return {
            "commands": [_introspect_parser(key, parsers[key])],
        }

    commands = [_introspect_parser(name, parsers[name]) for name in sorted(parsers.keys())]
    return {
        "commands": commands,
    }


def format_describe_text(
    *,
    cli_data: Optional[Dict[str, Any]] = None,
    presets: Optional[List[Dict[str, Any]]] = None,
    providers: Optional[List[Dict[str, Any]]] = None,
) -> str:
    """Format describe output as concise human-readable text."""
    lines: List[str] = []

    if cli_data is not None:
        cmds = cli_data.get("commands", [])
        lines.append(f"sanger-cli subcommands ({len(cmds)}):")
        lines.append("─" * 52)
        for cmd in cmds:
            lines.append(f"  {cmd['name']:<12} : {cmd['help']}")
            if len(cmds) == 1:
                lines.append("  Arguments:")
                for arg in cmd["arguments"]:
                    flag_str = ", ".join(arg["flags"])
                    req = " (required)" if arg["required"] else ""
                    lines.append(f"    {flag_str:<24} [{arg['type']}]{req}  {arg['help']}")

    if presets is not None:
        if lines:
            lines.append("")
        lines.append(f"Pipeline presets ({len(presets)}):")
        lines.append("─" * 52)
        for p in presets:
            lines.append(
                f"  {p['key']:<10} : min_len={p['min_len']}, min_qv={p['min_mean_qv']}, "
                f"min_q20={p['min_q20_pct']}%, trim={p['trim_method']}, provider={p['blast_provider']}"
            )

    if providers is not None:
        if lines:
            lines.append("")
        lines.append(f"BLAST providers ({len(providers)}):")
        lines.append("─" * 52)
        for prov in providers:
            kind = "local" if prov["is_local"] else "remote"
            custom = " (custom)" if prov["is_custom"] else ""
            lines.append(f"  {prov['key']:<14} [{kind}{custom}] default_db={prov['default_db']}")

    return "\n".join(lines)
