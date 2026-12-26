#!/usr/bin/env python3
"""
gen_penalty_config.py -- emit a Nextflow `-c` override config that sets the MSA 3.0
penalty scan + signature prioritisation, WITHOUT editing the pristine MSA_3 install.

MSA 3.0 list params (weak_thresholds, strong_thresholds, signatures_to_deprioritise,
signatures_to_prioritise) CANNOT be passed on the CLI as --flags -- Nextflow parses them
as strings. They must come from a config file overlaid with `-c`. This writes exactly that
file (a params{} block) so the caller can run:

    nextflow run <MSA_3>/run_auto_optimised_analysis.nf -c <this.config> -profile conda ...

Values are written as numeric Groovy lists (MSA 3.0 expects numbers, not strings).

Usage:
    gen_penalty_config.py -o out.config \
        --weak 0.0010,0.0020,0.0030,...,0.0200 --strong 0.0000 \
        [--deprioritise SBS28,SBS40] [--prioritise ...] [--cleanup-temp false]
"""
import argparse
import os


def _num_list(s):
    if s is None or str(s).strip() == "":
        return []
    return [float(x) for x in str(s).split(",") if x.strip() != ""]


def _str_list(s):
    if s is None or str(s).strip() == "":
        return []
    return [x.strip() for x in str(s).split(",") if x.strip() != ""]


def _groovy_num_list(vals):
    # keep a compact numeric literal, e.g. [0.001, 0.002, 0]
    return "[" + ", ".join(("%g" % v) for v in vals) + "]"


def _groovy_str_list(vals):
    return "[" + ", ".join("'%s'" % v for v in vals) + "]"


def groovy_value(v):
    """Format any Python value as a Nextflow/Groovy literal for a -c params{} block.
    bool -> true/false ; int/float -> number ; list -> [ ... ] ; 'a..b' -> range (no quotes) ;
    everything else -> single-quoted string."""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return "%g" % v
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(groovy_value(x) for x in v) + "]"
    s = str(v)
    a, sep, b = s.strip().partition("..")     # Groovy integer range, e.g. 0..20
    if sep and a.strip().lstrip("-").isdigit() and b.strip().lstrip("-").isdigit():
        return s.strip()
    return "'%s'" % s


def render(weak, strong, deprioritise=None, prioritise=None, cleanup_temp=False,
           extra=None):
    weak = weak or []
    strong = strong or [0.0]
    deprioritise = deprioritise or []
    prioritise = prioritise or []
    lines = [
        "// Nextflow -c override; MSA_3 install untouched.",
        "params {",
        "  weak_thresholds            = %s" % _groovy_num_list(weak),
        "  strong_thresholds          = %s" % _groovy_num_list(strong),
        "  signatures_to_deprioritise = %s" % _groovy_str_list(deprioritise),
        "  signatures_to_prioritise   = %s" % _groovy_str_list(prioritise),
        "  cleanup_temp               = %s" % ("true" if cleanup_temp else "false"),
    ]
    for k, v in (extra or {}).items():
        lines.append("  %-26s = %s" % (k, v))
    lines.append("}")
    return "\n".join(lines) + "\n"


def write_config(path, weak, strong, deprioritise=None, prioritise=None,
                 cleanup_temp=False, extra=None):
    text = render(weak, strong, deprioritise, prioritise, cleanup_temp, extra)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--out", required=True, help="Output .config path")
    ap.add_argument("--weak", required=True, help="Comma-separated weak thresholds")
    ap.add_argument("--strong", default="0.0000", help="Comma-separated strong thresholds")
    ap.add_argument("--deprioritise", default="", help="Comma-separated signatures to deprioritise")
    ap.add_argument("--prioritise", default="", help="Comma-separated signatures to prioritise")
    ap.add_argument("--cleanup-temp", default="false", choices=["true", "false"],
                    help="Nextflow cleanup_temp (default false for reliable -resume)")
    args = ap.parse_args()
    path = write_config(
        args.out, _num_list(args.weak), _num_list(args.strong),
        _str_list(args.deprioritise), _str_list(args.prioritise),
        cleanup_temp=(args.cleanup_temp == "true"),
    )
    print("wrote %s" % path)
    with open(path) as fh:
        print(fh.read())


if __name__ == "__main__":
    main()
