"""castpipe7q (2026-12-16): castpipe7p with the two-study subset tree behind an explicit flag. Gene trees only.

Reason: in screen_PART (sha256 23a6feff) the r2 detector also fired on other two-group patterns (clade B3, r8; 7.4 percent
of stored non-target sets), where the subset tree failed its own check. The fragment output never fired off target (0 of 516).

Behaviour: castpipe7p.run is called unchanged, so <prefix>.tree (castpipe7f's tree, byte for byte) and the fragment output
are exactly castpipe7p's.
  without --two-study: an r2 output is not emitted; the json keeps the detector values and a note naming the flag.
  with --two-study:    the r2 output is castpipe7p's (subset tree when the detector and the discordance gate pass, else withheld).
python castpipe7q.py <genes.tre> <prefix> [--two-study] [--seed NAME] [--bl-genes FILE] [--height H] [--cast-tree FILE]"""
import sys, json
import castpipe7p as C7P


def run(genes, prefix, seed=None, bl_genes=None, height="10M", cast_tree=None, two_study=False):
    tf, part = C7P.run(genes, prefix, seed=seed, bl_genes=bl_genes, height=height, cast_tree=cast_tree)
    part["version"] = "castpipe7q 2026-12-16"
    part["two_study_flag"] = bool(two_study)
    if not two_study:
        kept = []
        for o in part.get("outputs", []):
            if o.get("kind") == "r2":
                kept.append({"kind": "r2", "output": "not_requested", "reliability": "none",
                             "note": ("The two-study detector fired, but it also fires on other two-group designs where the subset tree is "
                                      "unreliable. If the data are two studies with few shared taxa, rerun with --two-study.")})
            else:
                kept.append(o)
        part["outputs"] = kept
        part["note"] = "no detector fired: no partial output" if not kept else "see outputs"
    json.dump(part, open(f"{prefix}.partial.json", "w"), indent=1)
    return tf, part


def main(argv):
    args, opt = list(argv), {}
    two = "--two-study" in args
    if two:
        args.remove("--two-study")
    for flag in ("--seed", "--bl-genes", "--height", "--cast-tree"):
        if flag in args:
            k = args.index(flag)
            opt[flag] = args[k + 1]
            del args[k:k + 2]
    if len(args) != 2:
        sys.exit(__doc__)
    print(run(args[0], args[1], seed=opt.get("--seed"), bl_genes=opt.get("--bl-genes"), height=opt.get("--height", "10M"),
              cast_tree=opt.get("--cast-tree"), two_study=two)[0])


if __name__ == "__main__":
    main(sys.argv[1:])
