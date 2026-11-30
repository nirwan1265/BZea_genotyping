"""Command-line interface: kintro <command> ...  (kintro <command> -h for the options)."""
import argparse
import csv
import gzip
import os
import sys
import time

from . import __version__, io
from .call import DEFAULTS, Setup, call_pool, floats


def _hmm_opts(p):
    g = p.add_argument_group("model options (defaults: the BZea settings)")
    g.add_argument("--rho-grid", default=DEFAULTS["rho_grid"], help="switch-rate scales to try")
    g.add_argument("--scale-grid", default=DEFAULTS["scale_grid"], help="per-pool scales of the DONOR level to try")
    g.add_argument("--const-d-grid", default=DEFAULTS["const_d_grid"], help="DONOR levels to try for taxa without an assembly")
    g.add_argument("--plants", default=DEFAULTS["plants"], help="plants per pool (comma list = averaged)")
    g.add_argument("--prior", default=DEFAULTS["prior"], help="B73,SEG,DONOR share expected (start and switch target)")
    g.add_argument("--cut-sigma", type=float, default=DEFAULTS["cut_sigma"])
    g.add_argument("--min-kmers", type=float, default=DEFAULTS["min_b73_kmers"], help="B73 k-mers a window needs")
    g.add_argument("--min-informative", type=float, default=DEFAULTS["min_new"], help="informative k-mers a switched window needs")
    g.add_argument("--eps", type=float, default=DEFAULTS["eps"], help="outlier share per state")
    g.add_argument("--rigidity", type=int, default=DEFAULTS["rigidity"], help="hysteresis run length (states_R)")
    g.add_argument("--no-spread", action="store_true", help="do not widen DONOR/SEG by the between-assembly spread (tau)")
    g.add_argument("--spread-half", type=int, default=DEFAULTS["d_spread_half"], help="windows each side to smooth tau over")


def _inputs(p, required=True):
    p.add_argument("--pools", required=required, help="SAMPLE ROLE GROUP table (ROLE: donor or control)")
    p.add_argument("--windows", required=required, help="folder of <SAMPLE>.tsv.gz window counts")
    p.add_argument("--reference", required=required, help="folder with B73.tsv.gz and <ASSEMBLY>.tsv.gz")
    p.add_argument("--assemblies", required=required, help="NAME:TAXON,... (assembly files in --reference)")
    p.add_argument("--maps", required=required, help="folder of <chr>.map genetic maps (bp ... cM)")


def _opts(a):
    return dict(rho_grid=a.rho_grid, scale_grid=a.scale_grid, const_d_grid=a.const_d_grid, plants=a.plants, prior=a.prior,
                cut_sigma=a.cut_sigma, min_b73_kmers=a.min_kmers, min_new=a.min_informative, eps=a.eps,
                rigidity=a.rigidity, d_spread=not a.no_spread, d_spread_half=a.spread_half)


def cmd_call(a):
    o = _opts(a)
    su = Setup(a.pools, a.windows, a.reference, a.assemblies, a.maps, level_dir=a.levels or "", fix_dir=a.informative or "",
               new_win_dir=a.informative_windows or "", new_ref_dir=a.informative_reference or "", d_spread=o["d_spread"],
               d_spread_half=o["d_spread_half"], min_b73_kmers=o["min_b73_kmers"], min_new=o["min_new"])
    samples = a.samples.split(",") if a.samples else [s for s in su.role if os.path.exists(f"{a.windows}/{s}.tsv.gz")]
    os.makedirs(a.out, exist_ok=True)
    for S in samples:
        call_pool(S, su, a.out, floats(o["rho_grid"]), floats(o["scale_grid"]), floats(o["const_d_grid"]),
                  [int(x) for x in o["plants"].split(",")], floats(o["prior"]), o["cut_sigma"], o["eps"], o["rigidity"],
                  o["d_spread"])


def cmd_collect(a):
    from .collect import collect
    collect(a.hmm, a.reference, a.out, window=a.window, noisy_sigma=a.noisy_sigma, plots=a.plots, rho=a.rho)


def cmd_levels(a):
    from .levels import learn_levels
    learn_levels(a.hmm, a.rho_file, a.reference, a.assemblies, a.out, taxa=a.taxa.split(",") if a.taxa else None,
                 plants=a.plants, noisy_sigma=a.noisy_sigma, k=a.k)


def cmd_choose(a):
    from .choose import choose
    choose(a.taxon, a.pools, a.windows, a.reference, a.informative_windows, a.informative_reference, a.hmm, a.rho_file,
           a.tracts, a.out, min_new=a.min_informative, min_pools=a.min_pools, gain=a.gain)


def cmd_run(a):
    from .workflow import run_all
    run_all(a.pools, a.windows, a.reference, a.assemblies, a.maps, a.out, a.informative_windows or "",
            a.informative_reference or "", jobs=a.jobs, plots=a.plots, **_opts(a))


def cmd_simulate(a):
    from .simulate import simulate
    asm = simulate(a.out, seed=a.seed, pools_per_taxon=a.pools_per_taxon)
    print(f"simulated data in {a.out} (assemblies: {asm})")


def accuracy(calls_dir, truth_file):
    """Share of windows whose called state equals the true one, over donor pools, and per true state."""
    import numpy as np
    truth = {}
    with gzip.open(truth_file, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            truth.setdefault(r["SAMPLE"], []).append((r["CHROM"], int(r["START"]), r["STATE"]))
    calls = {}
    with gzip.open(f"{calls_dir}/tracts_all.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            calls.setdefault((r["SAMPLE"], r["CHROM"]), []).append((int(r["START"]), int(r["END"]), r["STATE"]))
    n = {}; ok = {}
    for s, rows in truth.items():
        for c, st, true in rows:
            called = next((x[2] for x in calls.get((s, c), []) if x[0] <= st < x[1]), None)
            if called is None:
                continue
            n[true] = n.get(true, 0) + 1; ok[true] = ok.get(true, 0) + (called == true)
    tot = sum(n.values())
    return sum(ok.values()) / max(tot, 1), {k: ok[k] / n[k] for k in n}


def cmd_demo(a):
    from .simulate import simulate
    from .workflow import run_all
    t0 = time.time()
    data = f"{a.out}/data"
    asm = simulate(data, seed=a.seed)
    print(f"simulated {data}: 2 taxa (one with a single assembly), 48 pools, 10 B73 controls, 4 chromosomes")
    res = f"{a.out}/results"
    log = print if a.verbose else (lambda m: print(m) if m.startswith(("pass", "final", "rho")) else None)
    run_all(f"{data}/pools.tsv", f"{data}/windows", f"{data}/reference", asm, f"{data}/maps", res,
            f"{data}/informative/windows", f"{data}/informative/sets", jobs=a.jobs, log=log)
    out = {}
    for name, d in (("1 DONOR levels from assemblies", "1_assembly_levels"), ("2 + levels learned from pools", "2_learned_levels"),
                    ("3 + informative k-mers (final)", "3_informative")):
        out[name] = accuracy(f"{res}/{d}/calls", f"{data}/truth/states.tsv.gz")
    print("\nwindows called right (donor pools; true B73 / SEG / DONOR):")
    for k, (acc, per) in out.items():
        print(f"  {k:32s} {100 * acc:5.1f}%   ({100 * per.get('B73', 0):.1f} / {100 * per.get('SEG', 0):.1f} / "
              f"{100 * per.get('DONOR', 0):.1f}%)")
    print(f"done in {time.time() - t0:.0f} s; results in {res}/calls")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="kintro", description=__doc__.split("\n")[0] + " Version " + __version__ + ".")
    ap.add_argument("--version", action="version", version=f"kintro {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("call", help="score windows and run the HMM for some or all samples (one .npz per sample)")
    _inputs(p)
    p.add_argument("--out", required=True)
    p.add_argument("--samples", default="", help="comma list (default: every sample with window counts)")
    p.add_argument("--levels", help="folder of <TAXON>.npy DONOR levels (kintro levels)")
    p.add_argument("--informative", help="folder of <TAXON>.npz window choices (kintro choose)")
    p.add_argument("--informative-windows", help="folder <TAXON>/<SAMPLE>.tsv.gz of informative k-mer counts")
    p.add_argument("--informative-reference", help="folder with B73_inf_<TAXON>.tsv.gz")
    _hmm_opts(p); p.set_defaults(func=cmd_call)

    p = sub.add_parser("collect", help="pick rho over all pools and write tracts and a pool summary")
    p.add_argument("--hmm", required=True, help="folder of kintro call .npz files")
    p.add_argument("--reference", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--window", type=int, default=100000)
    p.add_argument("--noisy-sigma", type=float, default=0.15, help="pools noisier than this are flagged NOISY")
    p.add_argument("--rho", type=float, default=None, help="use this rho instead of the best")
    p.add_argument("--plots", action="store_true", help="one PDF page per pool (needs matplotlib)")
    p.set_defaults(func=cmd_collect)

    p = sub.add_parser("levels", help="learn each window's DONOR level from all pools of a taxon")
    p.add_argument("--hmm", required=True); p.add_argument("--rho-file", required=True)
    p.add_argument("--reference", required=True); p.add_argument("--assemblies", required=True)
    p.add_argument("--out", required=True); p.add_argument("--taxa", default="")
    p.add_argument("--plants", type=int, default=6); p.add_argument("--noisy-sigma", type=float, default=0.15)
    p.add_argument("--k", type=float, default=5.0, help="pseudo-pools for shrinking towards the assembly level")
    p.set_defaults(func=cmd_levels)

    p = sub.add_parser("choose", help="choose the windows that switch to a taxon's informative k-mers")
    p.add_argument("--taxon", required=True)
    p.add_argument("--pools", required=True); p.add_argument("--windows", required=True); p.add_argument("--reference", required=True)
    p.add_argument("--informative-windows", required=True); p.add_argument("--informative-reference", required=True)
    p.add_argument("--hmm", required=True); p.add_argument("--rho-file", required=True)
    p.add_argument("--tracts", required=True, help="tracts_all.tsv.gz of the run whose calls label the pools")
    p.add_argument("--out", required=True)
    p.add_argument("--min-informative", type=float, default=200); p.add_argument("--min-pools", type=int, default=5)
    p.add_argument("--gain", type=float, default=1.2, help="contrast must rise at least this much to switch")
    p.set_defaults(func=cmd_choose)

    p = sub.add_parser("run", help="the whole workflow: assembly levels, learned levels, then informative k-mers")
    _inputs(p)
    p.add_argument("--out", required=True)
    p.add_argument("--informative-windows", help="folder <TAXON>/<SAMPLE>.tsv.gz (enables pass 3)")
    p.add_argument("--informative-reference", help="folder with B73_inf_<TAXON>.tsv.gz")
    p.add_argument("--jobs", type=int, default=1, help="pools run in parallel")
    p.add_argument("--plots", action="store_true")
    _hmm_opts(p); p.set_defaults(func=cmd_run)

    p = sub.add_parser("simulate", help="write a small simulated data set with the true states")
    p.add_argument("--out", required=True); p.add_argument("--seed", type=int, default=1)
    p.add_argument("--pools-per-taxon", type=int, default=24)
    p.set_defaults(func=cmd_simulate)

    p = sub.add_parser("demo", help="simulate a data set, run the whole workflow and report accuracy")
    p.add_argument("--out", default="kintro_demo"); p.add_argument("--seed", type=int, default=1)
    p.add_argument("--jobs", type=int, default=1); p.add_argument("--verbose", action="store_true")
    p.set_defaults(func=cmd_demo)

    a = ap.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    sys.exit(main())
