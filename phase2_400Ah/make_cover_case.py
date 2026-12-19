"""Create a 0.5C case with unit lumped end-cover heating (1 W per end).

The response is linear (constant k, cp), so the unit response dT/dt gives the
cover-power sensitivity used to fit R_cover from the measured T1..T5 table.

Run inside WSL with the battery_project parent on sys.path:
    python3 make_cover_case.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import setup_400Ah_cases as s

cfg = dict(s.CASES["phase2_400Ah_0p5C"])
cfg["cover_power_per_end"] = 1.0
s.build_case("phase2_400Ah_0p5C_coverUnit", cfg)
