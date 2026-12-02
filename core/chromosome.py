from __future__ import annotations

from copy import deepcopy


def resolve_chromosome_config(config: dict, chrom: str) -> dict:
    resolved = deepcopy(config)
    templates = resolved.pop("chromosome_templates", {})
    overrides = resolved.pop("chromosome_overrides", {}).get(str(chrom), {})
    for key, value in templates.items():
        resolved[key] = value
    resolved.update(overrides)

    def format_values(value):
        if isinstance(value, dict):
            return {key: format_values(item) for key, item in value.items()}
        if isinstance(value, list):
            return [format_values(item) for item in value]
        if isinstance(value, str):
            return value.format(chrom=str(chrom))
        return value

    return format_values(resolved)
