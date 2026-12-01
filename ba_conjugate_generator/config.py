"""Runtime configuration."""

from __future__ import annotations

from dataclasses import dataclass


GENERATION_MODES = {"primary_docking", "broad_covalent", "manual_review"}
BATCH_CHANNELS = {
    "C24_amide": "C24 amides",
    "C24_ester": "C24 esters",
    "BA_O_acyl": "Bile acid O-acylation",
    "BA_O_glycoside": "Bile acid O-glycosides",
    "BA_polymeric_fragment_model": "Defined glucan fragments",
    "BA_O_sulfation": "Sulfate esters",
    "BA_O_phosphorylation": "Phosphate esters",
    "reactive_carbonyl": "Reactive carbonyl adducts",
}


@dataclass
class GeneratorConfig:
    mode: str = "broad_covalent"
    max_saccharide_dp: int = 5
    allow_dp6_to_dp10: bool = False
    enabled_channels: frozenset[str] | None = None

    def __post_init__(self) -> None:
        if self.mode not in GENERATION_MODES:
            raise ValueError(f"Unsupported generation mode: {self.mode}")
        if self.enabled_channels is not None and (unknown := self.enabled_channels.difference(BATCH_CHANNELS)):
            raise ValueError(f"Unsupported batch reaction channels: {', '.join(sorted(unknown))}")
        if self.max_saccharide_dp < 1:
            raise ValueError("max_saccharide_dp must be >= 1")
        if self.max_saccharide_dp > 10 and not self.allow_dp6_to_dp10:
            raise ValueError("DP > 10 is outside the prototype model")
