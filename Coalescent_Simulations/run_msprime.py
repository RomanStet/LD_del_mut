import argparse
import msprime

def format_decimal(x, precision=15):
    """Format a float in fixed decimal notation, trimming trailing zeros."""
    s = f"{x:.{precision}f}".rstrip("0").rstrip(".")
    return s

parser = argparse.ArgumentParser()
parser.add_argument("--N", type=int, required=True)
parser.add_argument("--mu", type=float, required=True)
parser.add_argument("--r", type=float, required=True)
parser.add_argument("--ploidy", type=int, required=True)
parser.add_argument("--length", type=float, required=True)
parser.add_argument("--samples", type=int, required=True)
parser.add_argument("--batch", type=int, required=True)
parser.add_argument("--rep", type=int, required=True)
args = parser.parse_args()

ts = msprime.sim_ancestry(
    args.samples,
    recombination_rate=args.r,
    sequence_length=args.length,
    ploidy=args.ploidy,
    population_size=args.N,
    discrete_genome=False,
    random_seed=args.rep*args.batch,
)

mts = msprime.sim_mutations(
    ts,
    rate=args.mu,
    discrete_genome=False,
    model=msprime.BinaryMutationModel(),
    random_seed=args.rep*args.batch,
)

outfile = f"N_{args.N}_mu_{args.mu}_r_{format_decimal(args.r)}_samples_{args.samples}_batch_{args.batch}_rep_{args.rep}.trees"
mts.dump(outfile)
