#!/usr/bin/env python3

import tskit
import sys

def format_decimal(x, precision=15):
    """Format a float in fixed decimal notation, trimming trailing zeros."""
    s = f"{x:.{precision}f}".rstrip("0").rstrip(".")
    return s

N = 25000
mu_values = [0.01]
r_values = [0.0004]
samples = 200
batch = 20
rep = 500

SCALE_FACTOR = 1_000_000  # converts continuous [0,1) positions into intergers on an arbitrary large scale

def scaled_positions(positions):
    return [int(round(x * SCALE_FACTOR)) + 1 for x in positions]

for mu in mu_values:
    for r in r_values:
        for j in range(1, batch + 1):
            for i in range(1, rep + 1):
                ts = tskit.load(f"N_{N}_mu_{mu}_r_{format_decimal(r)}_samples_{samples}_batch_{j}_rep_{i}.trees")
                with open(f"N_{N}_mu_{mu}_r_{format_decimal(r)}_samples_{samples}_batch_{j}_rep_{i}.vcf", "w") as vcf_file:
                    ts.write_vcf(vcf_file, position_transform=scaled_positions)


