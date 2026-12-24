"""Append the sibling network directory to the module search path.
Modules in policies keep precedence.
"""

import sys
from pathlib import Path

NETWORK_DIR = Path(__file__).resolve().parent.parent / "network"
if str(NETWORK_DIR) not in sys.path:
    sys.path.append(str(NETWORK_DIR))
