#!/usr/bin/env python3
"""Reproduce Fig 3 (gain, outlier loci) from scripts alone: python3 run_fig3.py [--from prep|pcs|scan|anc|combine|finemap|funnel] [--eta 0.05]. eta2 cutoff is a user decision (provisional 0.05)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_fig23_common import main
start = sys.argv[sys.argv.index("--from") + 1] if "--from" in sys.argv else "prep"
eta = float(sys.argv[sys.argv.index("--eta") + 1]) if "--eta" in sys.argv else 0.05
main('long', True, True, eta, start)
