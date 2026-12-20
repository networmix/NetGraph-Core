"""Append the sibling p1_amount directory to the module search path.
Modules in p2_transaction keep precedence.
"""

import sys
from pathlib import Path

P1_DIR = Path(__file__).resolve().parent.parent / "p1_amount"
if str(P1_DIR) not in sys.path:
    sys.path.append(str(P1_DIR))
