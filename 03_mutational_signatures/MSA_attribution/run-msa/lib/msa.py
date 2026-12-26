#!/usr/bin/env python3
"""
msa.py -- dedicated MSA 3.0 (Nextflow DSL2) runner.

Standalone and self-contained: it runs MSA 3.0 on a mutation matrix with a signature file and a
pre-configured parameter set. It has NO dependency on any upstream analysis -- given files +
parameters it runs MSA.

Subcommands (each takes --config <yaml>):
  run              generate the penalty/parameter -c config, launch one MSA run per `runs:` entry
  status           report Slurm job / output-file state for each run
  check-penalties  outlier check on each run's optimal_penalties.csv (flags culprit signatures)
  rerun            re-launch runs with culprit signatures added to signatures_to_deprioritise
  all              run -> (local only: wait) -> check-penalties

Inputs per run: a SigProfiler matrix (`inputs.matrix_file` or per-run `matrix_file:`) and a
`signature_file`. Both go straight to MSA via --input_mutation_table / --signatures_file, which
MSA 3.0 converts internally -- no pre-conversion step is needed.

Design: every MSA parameter (penalties, deprioritise/prioritise, `penalties.msa_params`) is applied
through a generated Nextflow `-c` override written to <output_folder>/scripts/ -- the MSA_3 install
is never modified. Signatures are 100% user-driven (never inferred).
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gen_penalty_config  # noqa: E402
import penalty_check       # noqa: E402

try:
    import yaml
except ImportError:
    sys.stderr.write("msa.py needs PyYAML. Activate the conda env from your config "
                     "(conda.env_name) or `pip install pyyaml`.\n")
    raise


# ----------------------------- config ----------------------------- #

def load_config(path):
    if not os.path.isfile(path):
        raise SystemExit("Config not found: %s" % path)
    with open(path) as fh:
        cfg = yaml.safe_load(fh) or {}
    return cfg


def _need(cfg, dotted, hint=""):
    """Fetch cfg['a']['b']... ; raise a clear error if missing/empty."""
    cur = cfg
    for k in dotted.split("."):
        if not isinstance(cur, dict) or k not in cur or cur[k] in (None, "", []):
            raise SystemExit(
                "Config is missing required field '%s'%s.\n"
                "Please add it to your config file (see config.example.yaml)."
                % (dotted, (" (" + hint + ")") if hint else ""))
        cur = cur[k]
    return cur


def _get(cfg, dotted, default=None):
    cur = cfg
    for k in dotted.split("."):
        if not isinstance(cur, dict) or k not in cur:
            return default
        cur = cur[k]
    return cur if cur is not None else default


def results_dir(cfg):
    return os.path.join(_need(cfg, "msa.output_folder"), "results")


def scripts_dir(cfg):
    return os.path.join(_need(cfg, "msa.output_folder"), "scripts")


def logs_dir(cfg):
    return os.path.join(_need(cfg, "msa.output_folder"), "logs")


def run_output_dir(cfg, run):
    dataset = _need(cfg, "msa.dataset")
    return os.path.join(results_dir(cfg), "MSA_%s_%s" % (dataset, run["label"]))


def matrix_file(cfg, run):
    """The SigProfiler matrix this run attributes. Handed to MSA 3.0 as --input_mutation_table
    (MSA converts it internally; MSA 3.0's --input_tables default-dir path is NOT honoured because
    its staging hardcodes projectDir). Resolution: run['matrix_file'] -> inputs.matrix_file."""
    m = (run or {}).get("matrix_file") or _get(cfg, "inputs.matrix_file")
    if not m:
        raise SystemExit(
            "No input matrix. Set `inputs.matrix_file` (or a per-run `matrix_file:`) to the\n"
            "  SigProfiler matrix you want to attribute, e.g. /path/to/MyProject.SBS96.all")
    return m


# ----------------------------- run ----------------------------- #

def penalty_config_path(cfg, run):
    return os.path.join(scripts_dir(cfg), "msa_penalties_%s.config" % run["label"])


def write_penalty_config(cfg, run, deprioritise=None):
    weak = _need(cfg, "penalties.weak_thresholds")
    strong = _get(cfg, "penalties.strong_thresholds", [0.0])
    depr = deprioritise if deprioritise is not None else _get(cfg, "penalties.signatures_to_deprioritise", [])
    prio = _get(cfg, "penalties.signatures_to_prioritise", [])
    # Full MSA nextflow parameter set (imported from run_auto_optimised_analysis_SBS_Synthetic.nf):
    # written verbatim into the -c override and APPLIED to the MSA 3.0 run. Each value keeps its
    # config type (bool/number/list/'a..b' range) via groovy_value(). weak/strong/deprioritise/
    # prioritise stay the primary knobs and are not duplicated in msa_params.
    msa_params = _get(cfg, "penalties.msa_params", {}) or {}
    extra = {k: gen_penalty_config.groovy_value(v) for k, v in msa_params.items()}
    path = penalty_config_path(cfg, run)
    gen_penalty_config.write_config(
        path,
        weak=[float(x) for x in weak],
        strong=[float(x) for x in strong],
        deprioritise=list(depr or []),
        prioritise=list(prio or []),
        cleanup_temp=False,
        extra=extra,
    )
    return path


def _launcher_args(cfg, run, resume):
    out_dir = run_output_dir(cfg, run)
    args = [
        "--conda-sh", _need(cfg, "conda.conda_sh"),
        "--env", _need(cfg, "conda.env_name"),
        "--msa-home", _need(cfg, "msa.msa_home"),
        "--penalty-config", penalty_config_path(cfg, run),
        "--dataset", _need(cfg, "msa.dataset"),
        "--output-path", out_dir,
        "--input-mutation-table", matrix_file(cfg, run),
        "--signatures-file", run["signature_file"],
        "--mutation-type", run["mutation_type"],
    ]
    nxf_ver = _get(cfg, "msa.nxf_ver", "")
    if nxf_ver:
        args += ["--nxf-ver", str(nxf_ver)]
    if run["mutation_type"] == "SBS" and run.get("sbs_context"):
        args += ["--sbs-context", str(run["sbs_context"])]
    if resume:
        args += ["--resume"]
    if _get(cfg, "compute.mode") == "local":
        args += ["--local-cpus", str(_get(cfg, "compute.local.cpus", 32))]
    return args


def _sbatch_wrapper(cfg, run, resume):
    """Write a Slurm wrapper that calls run_msa_nextflow.sh; return its path."""
    s = _need(cfg, "compute.slurm")
    out_dir = run_output_dir(cfg, run)
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(logs_dir(cfg), exist_ok=True)
    launcher = os.path.join(HERE, "run_msa_nextflow.sh")
    args = " ".join("'%s'" % a for a in _launcher_args(cfg, run, resume))
    body = "#!/bin/bash\n"
    body += "#SBATCH -J MSA_%s\n" % run["label"]
    body += "#SBATCH -N 1\n#SBATCH -n %s\n" % s.get("cpus", 50)
    body += "#SBATCH -t %s\n" % s.get("time", "300:00:00")
    body += "#SBATCH -p %s\n#SBATCH -q %s\n#SBATCH -A %s\n" % (s["partition"], s["qos"], s["account"])
    body += "#SBATCH --mem=%s\n" % s.get("mem", "256G")
    body += "#SBATCH -o %s/MSA_%s.out\n#SBATCH -e %s/MSA_%s.err\n\n" % (
        logs_dir(cfg), run["label"], logs_dir(cfg), run["label"])
    body += "bash '%s' %s\n" % (launcher, args)
    path = os.path.join(scripts_dir(cfg), "sbatch_MSA_%s.sh" % run["label"])
    os.makedirs(scripts_dir(cfg), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(body)
    return path


def cmd_run(cfg, resume=False, background=False):
    runs = _need(cfg, "runs")
    os.makedirs(scripts_dir(cfg), exist_ok=True)
    mode = _get(cfg, "compute.mode", "slurm")
    launcher = os.path.join(HERE, "run_msa_nextflow.sh")
    submitted = {}
    for run in runs:
        mtx = matrix_file(cfg, run)
        if not os.path.isfile(mtx):
            raise SystemExit(
                "MSA run: input matrix not found: %s\n"
                "  Set `inputs.matrix_file` (or a per-run `matrix_file:`) to an existing\n"
                "  SigProfiler matrix, e.g. /path/to/MyProject.SBS96.all" % mtx)
        if not os.path.isfile(run["signature_file"]):
            raise SystemExit("MSA run: signature_file not found: %s" % run["signature_file"])
        write_penalty_config(cfg, run)
        if mode == "slurm":
            wrapper = _sbatch_wrapper(cfg, run, resume)
            out = subprocess.run(["sbatch", "--parsable", wrapper],
                                 capture_output=True, text=True)
            if out.returncode != 0:
                print("sbatch failed for %s: %s" % (run["label"], out.stderr), file=sys.stderr)
                continue
            jobid = out.stdout.strip().split(";")[0]
            submitted[run["label"]] = jobid
            print("submitted MSA_%s -> job %s (wrapper: %s)" % (run["label"], jobid, wrapper))
        else:
            args = _launcher_args(cfg, run, resume)
            cmd = ["bash", launcher] + args
            print("running MSA_%s locally: %s" % (run["label"], run_output_dir(cfg, run)))
            if background:
                logf = os.path.join(logs_dir(cfg), "MSA_%s.local.log" % run["label"])
                os.makedirs(logs_dir(cfg), exist_ok=True)
                with open(logf, "w") as lf:
                    subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT)
                print("  backgrounded; log -> %s" % logf)
            else:
                subprocess.run(cmd, check=True)
    # record submitted job ids for status/resume
    if submitted:
        os.makedirs(logs_dir(cfg), exist_ok=True)
        with open(os.path.join(logs_dir(cfg), "msa_jobs.json"), "w") as fh:
            json.dump(submitted, fh, indent=2)
    return submitted


# ----------------------------- status ----------------------------- #

def _expected_attribution(cfg, run):
    dataset = _need(cfg, "msa.dataset")
    return os.path.join(run_output_dir(cfg, run), "output_tables", dataset,
                        "pruned_attribution_%s_%s_abs_mutations.csv"
                        % (dataset, run["mutation_type"]))


def cmd_status(cfg):
    runs = _need(cfg, "runs")
    jobs = {}
    jpath = os.path.join(logs_dir(cfg), "msa_jobs.json")
    if os.path.isfile(jpath):
        with open(jpath) as fh:
            jobs = json.load(fh)
    running = set()
    try:
        q = subprocess.run(["squeue", "-h", "-o", "%A"], capture_output=True, text=True)
        running = set(q.stdout.split())
    except FileNotFoundError:
        pass
    for run in runs:
        att = _expected_attribution(cfg, run)
        done = os.path.isfile(att)
        jid = jobs.get(run["label"])
        state = "DONE" if done else ("RUNNING(job %s)" % jid if jid in running else "PENDING/UNKNOWN")
        print("MSA_%s: %s\n    attribution: %s" % (run["label"], state, att))


# ----------------------------- penalties ----------------------------- #

def cmd_check_penalties(cfg, write_json=True):
    runs = _need(cfg, "runs")
    ratio = float(_get(cfg, "penalties.outlier_ratio_threshold", 3.0))
    reports = {}
    for run in runs:
        out_dir = run_output_dir(cfg, run)
        pen_dir = os.path.join(out_dir, "outputs_optimisation",
                               "SIM_" + _need(cfg, "msa.dataset"), run["mutation_type"])
        if not os.path.isfile(os.path.join(pen_dir, "optimal_penalties.csv")):
            print("MSA_%s: no optimal_penalties.csv yet (run not finished?): %s"
                  % (run["label"], pen_dir))
            continue
        res = penalty_check.analyse(pen_dir, ratio_threshold=ratio)
        print(penalty_check.format_summary(res))
        print("")
        reports[run["label"]] = res
        if write_json:
            os.makedirs(logs_dir(cfg), exist_ok=True)
            with open(os.path.join(logs_dir(cfg), "penalty_report_%s.json" % run["label"]), "w") as fh:
                json.dump(res, fh, indent=2)
    return reports


def cmd_rerun(cfg, background=False):
    """Re-launch outlier runs with culprit signatures de-prioritised (from the check)."""
    reports = cmd_check_penalties(cfg, write_json=True)
    runs = {r["label"]: r for r in _need(cfg, "runs")}
    mode = _get(cfg, "compute.mode", "slurm")
    launcher = os.path.join(HERE, "run_msa_nextflow.sh")
    for label, res in reports.items():
        if not res["outlier"]:
            print("MSA_%s: not an outlier; skipping rerun." % label)
            continue
        run = runs[label]
        culprits = res["recommended_deprioritise"]
        print("MSA_%s: re-running with signatures_to_deprioritise=%s" % (label, culprits))
        write_penalty_config(cfg, run, deprioritise=culprits)
        if mode == "slurm":
            wrapper = _sbatch_wrapper(cfg, run, resume=False)
            out = subprocess.run(["sbatch", "--parsable", wrapper], capture_output=True, text=True)
            print("  submitted -> job %s" % out.stdout.strip())
        else:
            cmd = ["bash", launcher] + _launcher_args(cfg, run, resume=False)
            if background:
                logf = os.path.join(logs_dir(cfg), "MSA_%s.rerun.log" % label)
                with open(logf, "w") as lf:
                    subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT)
                print("  backgrounded; log -> %s" % logf)
            else:
                subprocess.run(cmd, check=True)


# ----------------------------- all ----------------------------- #

def cmd_all(cfg, background=False):
    cmd_run(cfg, resume=False, background=background)
    if _get(cfg, "compute.mode") == "slurm" or background:
        print("\nRuns launched. When they finish: msa.py check-penalties  (poll: msa.py status)")
        return
    # local foreground: runs already completed
    cmd_check_penalties(cfg)
    if _get(cfg, "penalties.auto_rerun", False):
        cmd_rerun(cfg, background=background)


# ----------------------------- cli ----------------------------- #

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["run", "status", "check-penalties", "rerun", "all"])
    ap.add_argument("--config", required=True)
    ap.add_argument("--resume", action="store_true", help="Nextflow -resume (run)")
    ap.add_argument("--background", action="store_true", help="Local runs in background")
    a = ap.parse_args()
    cfg = load_config(a.config)
    if a.command == "run":
        cmd_run(cfg, resume=a.resume, background=a.background)
    elif a.command == "status":
        cmd_status(cfg)
    elif a.command == "check-penalties":
        cmd_check_penalties(cfg)
    elif a.command == "rerun":
        cmd_rerun(cfg, background=a.background)
    elif a.command == "all":
        cmd_all(cfg, background=a.background)


if __name__ == "__main__":
    main()
