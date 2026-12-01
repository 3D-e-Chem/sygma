"""
SyGMa comes currently with two rulesets:

phase1
    Phase 1 metabolism rules include mainly different types of oxidation, hydrolysis, reduction
    and condensation reactions

phase2
    Phase 2 metabolism rules include severaly conjugation reaction,
    i.e. with glucuronyl, sulfate, methyl and acetyl
"""
import os

_rules_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "rules")

ruleset = {
    "phase1": os.path.join(_rules_dir, "phase1.txt"),
    "phase2": os.path.join(_rules_dir, "phase2.txt"),
}
