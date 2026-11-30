"""The whole calling workflow in one function, run in three passes:

  1. HMM with DONOR levels from the assemblies       -> collect (rho, calls)
  2. learn DONOR levels from all pools of each taxon -> HMM with learned levels -> collect
  3. (if informative k-mer counts are given) choose the windows that switch to informative k-mers, from pass 2's
     calls -> HMM with learned levels and informative k-mers -> collect: the final calls
Each pass writes to its own folder in out_dir (1_assembly_levels, 2_learned_levels, 3_informative); the final calls
are in out_dir/calls.
"""
import os
import shutil
from concurrent.futures import ProcessPoolExecutor

from . import io
from .call import DEFAULTS, Setup, call_pool, floats
from .choose import choose
from .collect import collect
from .levels import learn_levels


def _run_one(args):
    S, setup_kw, call_kw, out = args
    su = Setup(**setup_kw, log=lambda *_: None)
    return call_pool(S, su, out, log=lambda *_: None, **call_kw)


def run_hmm(samples, setup_kw, call_kw, out, jobs=1, log=print):
    os.makedirs(out, exist_ok=True)
    if jobs <= 1:
        su = Setup(**setup_kw, log=log)
        for S in samples:
            call_pool(S, su, out, log=log, **call_kw)
    else:
        with ProcessPoolExecutor(jobs) as ex:
            for msg in ex.map(_run_one, [(S, setup_kw, call_kw, out) for S in samples]):
                if msg:
                    log(msg)


def run_all(pools, windows, reference, assemblies, maps, out_dir, informative_windows="", informative_reference="",
            jobs=1, plots=False, log=print, **opts):
    o = {**DEFAULTS, **{k: v for k, v in opts.items() if v is not None}}
    role, group = io.read_pools(pools)
    samples = [s for s in role if os.path.exists(f"{windows}/{s}.tsv.gz")]
    call_kw = dict(rho_grid=floats(o["rho_grid"]), scale_grid=floats(o["scale_grid"]), const_grid=floats(o["const_d_grid"]),
                   plants=[int(x) for x in str(o["plants"]).split(",")], prior=floats(o["prior"]), cut_sigma=o["cut_sigma"],
                   eps=o["eps"], rigidity=o["rigidity"], d_spread=o["d_spread"])
    base_kw = dict(pools_tsv=pools, win_dir=windows, ref_dir=reference, assemblies=assemblies, map_dir=maps,
                   d_spread=o["d_spread"], d_spread_half=o["d_spread_half"], min_b73_kmers=o["min_b73_kmers"],
                   min_new=o["min_new"])
    p1, p2, p3 = (f"{out_dir}/{x}" for x in ("1_assembly_levels", "2_learned_levels", "3_informative"))
    log(f"pass 1: {len(samples)} samples, DONOR levels from the assemblies")
    run_hmm(samples, base_kw, call_kw, f"{p1}/hmm", jobs, log)
    collect(f"{p1}/hmm", reference, f"{p1}/calls", log=log)
    log("pass 2: DONOR levels learned from the pools")
    learn_levels(f"{p1}/hmm", f"{p1}/calls/rho_loglik.tsv", reference, assemblies, f"{p2}/levels", log=log)
    run_hmm(samples, {**base_kw, "level_dir": f"{p2}/levels"}, call_kw, f"{p2}/hmm", jobs, log)
    collect(f"{p2}/hmm", reference, f"{p2}/calls", log=log)
    final = p2
    if informative_windows and informative_reference:
        log("pass 3: informative k-mers where they raise the SEG/DONOR contrast")
        taxa = sorted({group[s] for s in samples if role[s] == "donor"})
        for t in taxa:
            if os.path.exists(f"{informative_reference}/B73_inf_{t}.tsv.gz"):
                choose(t, pools, windows, reference, informative_windows, informative_reference, f"{p2}/hmm",
                       f"{p2}/calls/rho_loglik.tsv", f"{p2}/calls/tracts_all.tsv.gz", f"{p3}/choice", log=log)
        run_hmm(samples, {**base_kw, "level_dir": f"{p2}/levels", "fix_dir": f"{p3}/choice",
                          "new_win_dir": informative_windows, "new_ref_dir": informative_reference},
                call_kw, f"{p3}/hmm", jobs, log)
        collect(f"{p3}/hmm", reference, f"{p3}/calls", plots=plots, log=log)
        final = p3
    elif plots:
        collect(f"{p2}/hmm", reference, f"{p2}/calls", plots=True, log=log)
    if os.path.exists(f"{out_dir}/calls"):
        shutil.rmtree(f"{out_dir}/calls")
    shutil.copytree(f"{final}/calls", f"{out_dir}/calls")
    log(f"final calls: {out_dir}/calls (from {os.path.basename(final)})")
    return f"{out_dir}/calls"
